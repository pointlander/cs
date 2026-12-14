// Copyright 2026 The CS Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import "math"

// Chain is a series string of Casimir devices.
//
// Each device has its two plates tied into one terminal. The top plate lies
// over the bottom plate, the same size, so the bottom plate is not visible.
// The plates sandwich the pillars so only the left side of each pillar is
// visible. Metal joins the pillars there and sticks out of the sandwich.
// It is the other terminal. The plates of device i are wired to the connector of
// device i+1, so the device voltages add. The load closes the string from
// the connector of the first device to the plates of the last.
//
// v[i] = φ_plates − φ_connector of that device. Positive v means electrons have
// accumulated on the pillars. Junction.Gamma and Junction.C are the totals
// for one device.
type Chain struct {
	Junction
	Devices int
	Load    float64 // ohms; 0 means open circuit
	T       float64
	V       []float64
}

func (c *Chain) init(v0 float64) {
	c.V = make([]float64, c.Devices)
	for i := range c.V {
		c.V[i] = v0
	}
}

// StackVoltage is the end-to-end voltage, connector of the first device to
// plates of the last.
func (c *Chain) StackVoltage() float64 {
	return stackOf(c.V)
}

func stackOf(v []float64) float64 {
	var s float64
	for _, vi := range v {
		s += vi
	}
	return s
}

// LoadCurrent is the series current through the load.
func (c *Chain) LoadCurrent() float64 {
	if c.Load <= 0 || len(c.V) == 0 {
		return 0
	}
	return c.StackVoltage() / c.Load
}

// LoadPower is V·I in the load.
func (c *Chain) LoadPower() float64 {
	if len(c.V) == 0 {
		return 0
	}
	return c.StackVoltage() * c.LoadCurrent()
}

func (c *Chain) seriesCurrent(v []float64) float64 {
	if c.Load <= 0 || len(v) == 0 {
		return 0
	}
	return stackOf(v) / c.Load
}

// residual is the KCL residual of each device. The same series current
// leaves every device, so F_i = I_tunnel(v_i) − I_series.
func (c *Chain) residual(v []float64) []float64 {
	iSeries := c.seriesCurrent(v)
	f := make([]float64, len(v))
	for i := range v {
		f[i] = c.Current(v[i], c.T) - iSeries
	}
	return f
}

// jacobian of residual. dI/dv is negative, and the shared load couples
// every device to every other device.
func (c *Chain) jacobian(v []float64) [][]float64 {
	n := len(v)
	j := make([][]float64, n)
	beta := e / (kB * c.T)
	voc := c.openCircuitVoltage(c.T)
	share := 0.0
	if c.Load > 0 {
		share = 1 / c.Load
	}
	for i := 0; i < n; i++ {
		j[i] = make([]float64, n)
		dI := 0.0
		if c.Gamma != 0 && c.Alpha > 0 {
			x := 0.5 * beta * (voc - v[i])
			dI -= beta * e * c.Gamma * math.Cosh(clamp(x, 40))
		}
		for k := 0; k < n; k++ {
			j[i][k] = -share
		}
		j[i][i] += dI
	}
	return j
}

func clamp(x, lim float64) float64 {
	if x > lim {
		return lim
	}
	if x < -lim {
		return -lim
	}
	return x
}

// Steady solves KCL for the device voltages. It returns false if Newton
// does not settle.
func (c *Chain) Steady() bool {
	n := c.Devices
	if n < 1 {
		return false
	}
	if c.V == nil {
		guess := 0.0
		if c.Alpha > 1 {
			guess = 0.5 * c.openCircuitVoltage(c.T)
		}
		c.init(guess)
	}
	if c.Gamma == 0 {
		for i := range c.V {
			c.V[i] = 0
		}
		return true
	}
	for iter := 0; iter < 50; iter++ {
		f := c.residual(c.V)
		maxF := 0.0
		for _, fi := range f {
			if math.Abs(fi) > maxF {
				maxF = math.Abs(fi)
			}
		}
		step := solve(c.jacobian(c.V), f)
		if step == nil {
			return false
		}
		maxStep := 0.0
		maxV := 0.0
		for i, s := range step {
			if math.Abs(s) > maxStep {
				maxStep = math.Abs(s)
			}
			if math.Abs(c.V[i]) > maxV {
				maxV = math.Abs(c.V[i])
			}
		}
		// Stop when the correction is far below a nanovolt-scale absolute
		// error and the KCL residual is a negligible fraction of eΓ.
		if maxStep < 1e-12*(1+maxV) && maxF < 1e-6*e*c.Gamma {
			return true
		}
		// Damped update. The I–V is convex, so a full Newton step is usually
		// fine; the clamp keeps a wild first guess from crossing into overflow.
		ok := false
		for _, scale := range []float64{1, 0.5, 0.25, 0.1} {
			trial := make([]float64, n)
			for i := range trial {
				trial[i] = c.V[i] - scale*step[i]
			}
			tr := c.residual(trial)
			maxT := 0.0
			for _, fi := range tr {
				if math.Abs(fi) > maxT {
					maxT = math.Abs(fi)
				}
			}
			if maxT < maxF {
				c.V = trial
				ok = true
				break
			}
		}
		if !ok {
			for i := range c.V {
				c.V[i] -= 0.1 * step[i]
			}
		}
	}
	return false
}

// solve returns A^{-1} b. A is overwritten.
func solve(a [][]float64, b []float64) []float64 {
	n := len(b)
	aug := make([][]float64, n)
	for i := 0; i < n; i++ {
		aug[i] = make([]float64, n+1)
		copy(aug[i], a[i])
		aug[i][n] = b[i]
	}
	for col := 0; col < n; col++ {
		pivot := col
		for r := col + 1; r < n; r++ {
			if math.Abs(aug[r][col]) > math.Abs(aug[pivot][col]) {
				pivot = r
			}
		}
		if math.Abs(aug[pivot][col]) < 1e-30 {
			return nil
		}
		aug[col], aug[pivot] = aug[pivot], aug[col]
		div := aug[col][col]
		for k := col; k <= n; k++ {
			aug[col][k] /= div
		}
		for r := 0; r < n; r++ {
			if r == col {
				continue
			}
			factor := aug[r][col]
			for k := col; k <= n; k++ {
				aug[r][k] -= factor * aug[col][k]
			}
		}
	}
	x := make([]float64, n)
	for i := 0; i < n; i++ {
		x[i] = aug[i][n]
	}
	return x
}

// deriv writes C dv/dt from KCL into dst.
func (c *Chain) deriv(v, dst []float64) {
	f := c.residual(v)
	for i := range dst {
		dst[i] = f[i] / c.C
	}
}

// energy of the device capacitors.
func (c *Chain) energy(v []float64) float64 {
	var s float64
	for _, vi := range v {
		s += 0.5 * c.C * vi * vi
	}
	return s
}

// Ledger is the integrated energy balance of a transient.
//
// Electrically, power supplied by the tunnel elements equals the sum of
// capacitor storage and load dissipation:
//
//	EFromJunctions = ΔECap + ELoad + ELinks
//
// ELinks is zero: the wall-to-pillar ties are ideal wires.
// EFromJunctions is positive when the junctions act as a source. Under
// detailed balance (α = 1) it is never positive for this RC chain: a
// charged chain only discharges. A ratchet (α ≠ 1) makes it positive,
// and that surplus is not supplied by the static Casimir energy.
type Ledger struct {
	ECap0, ECap1   float64
	ELoad, ELinks  float64
	EFromJunctions float64
	Steps          int
	Time           float64
}

// Unaccounted is the electrical identity residual. A correct integrator
// keeps it near zero for either closure.
func (l Ledger) Unaccounted() float64 {
	return l.EFromJunctions - ((l.ECap1 - l.ECap0) + l.ELoad + l.ELinks)
}

// Simulate integrates the chain from its current voltages for duration
// seconds and returns the energy ledger. dt <= 0 picks a step from the
// fastest RC time in the network.
func (c *Chain) Simulate(duration, dt float64) Ledger {
	if c.V == nil {
		c.init(0)
	}
	led := Ledger{ECap0: c.energy(c.V)}
	if duration <= 0 || c.C <= 0 {
		led.ECap1 = led.ECap0
		return led
	}
	if dt <= 0 {
		// Common-mode stiffness is G + N/R. Difference modes are just G.
		g := c.Conductance(c.T)
		if c.Load > 0 {
			g += float64(len(c.V)) / c.Load
		}
		if g == 0 {
			led.ECap1 = led.ECap0
			led.Time = duration
			return led
		}
		// Stage quadrature on a step of 0.02 RC keeps the ledger inside
		// a part in 10^6 of the stored energy.
		dt = 0.02 * c.C / g
	}
	steps := int(duration / dt)
	if steps < 1 {
		steps = 1
		dt = duration
	}
	n := len(c.V)
	k1 := make([]float64, n)
	k2 := make([]float64, n)
	k3 := make([]float64, n)
	k4 := make([]float64, n)
	tmp := make([]float64, n)
	for s := 0; s < steps; s++ {
		dE := c.rk4(k1, k2, k3, k4, tmp, dt)
		led.ELoad += dE[0]
		led.ELinks += dE[1]
		led.EFromJunctions += dE[2]
	}
	led.ECap1 = c.energy(c.V)
	led.Steps = steps
	led.Time = float64(steps) * dt
	return led
}

// powerAt returns load dissipation, link dissipation (always zero), and
// electrical power delivered by the tunnel elements (Σ v_i I_i).
func (c *Chain) powerAt(v []float64) [3]float64 {
	var p [3]float64
	if c.Load > 0 && len(v) > 0 {
		iSeries := stackOf(v) / c.Load
		p[0] = stackOf(v) * iSeries
	}
	for _, vi := range v {
		p[2] += vi * c.Current(vi, c.T)
	}
	return p
}

// rk4 advances the chain one step. The returned increments are the RK4
// quadrature of load dissipation, link dissipation and junction power.
func (c *Chain) rk4(k1, k2, k3, k4, tmp []float64, dt float64) [3]float64 {
	v := c.V
	g0 := c.powerAt(v)
	c.deriv(v, k1)
	for i := range v {
		tmp[i] = v[i] + 0.5*dt*k1[i]
	}
	c.deriv(tmp, k2)
	g1 := c.powerAt(tmp)
	for i := range v {
		tmp[i] = v[i] + 0.5*dt*k2[i]
	}
	c.deriv(tmp, k3)
	g2 := c.powerAt(tmp)
	for i := range v {
		tmp[i] = v[i] + dt*k3[i]
	}
	c.deriv(tmp, k4)
	g3 := c.powerAt(tmp)
	for i := range v {
		v[i] += dt * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6
	}
	var dE [3]float64
	for k := 0; k < 3; k++ {
		dE[k] = dt / 6 * (g0[k] + 2*g1[k] + 2*g2[k] + g3[k])
	}
	return dE
}
