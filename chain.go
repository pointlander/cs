// Copyright 2026 The CS Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import "math"

// Chain is a line of pillar segments between two wall electrodes.
//
// The walls are one electrical node. Pillars are tied together along the
// line by Link conductance and exchange electrons with the walls by
// tunneling. The load sits between the wall node and pillar 0, the contact.
//
// v[i] = φ_wall − φ_pillar. Positive v means electrons have accumulated
// on that pillar. Every segment uses the same junction parameters; Gamma
// and C on Junction are already the per-segment totals.
type Chain struct {
	Junction
	Segments int
	Link     float64 // siemens between neighbouring segments
	Load     float64 // ohms; 0 means open circuit
	T        float64
	V        []float64
}

func (c *Chain) init(v0 float64) {
	c.V = make([]float64, c.Segments)
	for i := range c.V {
		c.V[i] = v0
	}
}

// residual is the KCL residual whose roots are the steady voltages.
// F_i = 0 is C dv_i/dt = 0 written as the current into each pillar node.
func (c *Chain) residual(v []float64) []float64 {
	n := len(v)
	f := make([]float64, n)
	for i := 0; i < n; i++ {
		f[i] = c.Current(v[i], c.T)
		if i > 0 {
			f[i] -= c.Link * (v[i] - v[i-1])
		}
		if i+1 < n {
			f[i] -= c.Link * (v[i] - v[i+1])
		}
		if i == 0 && c.Load > 0 {
			f[i] -= v[0] / c.Load
		}
	}
	return f
}

// jacobian of residual. dI/dv is negative.
func (c *Chain) jacobian(v []float64) [][]float64 {
	n := len(v)
	j := make([][]float64, n)
	beta := e / (kB * c.T)
	voc := c.openCircuitVoltage(c.T)
	for i := 0; i < n; i++ {
		j[i] = make([]float64, n)
		x := 0.5 * beta * (voc - v[i])
		dI := -beta * e * c.Gamma * math.Cosh(clamp(x, 40))
		diag := dI
		if i > 0 {
			diag -= c.Link
			j[i][i-1] = c.Link
		}
		if i+1 < n {
			diag -= c.Link
			j[i][i+1] = c.Link
		}
		if i == 0 && c.Load > 0 {
			diag -= 1 / c.Load
		}
		j[i][i] = diag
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

// Steady solves KCL for the pillar voltages. It returns false if Newton
// does not settle.
func (c *Chain) Steady() bool {
	n := c.Segments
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

// LoadCurrent is the conventional current through the load, into pillar 0.
func (c *Chain) LoadCurrent() float64 {
	if c.Load <= 0 || len(c.V) == 0 {
		return 0
	}
	return c.V[0] / c.Load
}

// LoadPower is V·I in the load.
func (c *Chain) LoadPower() float64 {
	i := c.LoadCurrent()
	if len(c.V) == 0 {
		return 0
	}
	return c.V[0] * i
}

// LinkCurrent returns the conventional current flowing from segment i+1
// into segment i (toward the contact when electrons are leaving that way).
func (c *Chain) LinkCurrent(i int) float64 {
	// Conventional current from i+1 into i equals G (φ_{i+1} − φ_i) = G (v_i − v_{i+1}).
	return c.Link * (c.V[i] - c.V[i+1])
}

// TunnelCurrent is the sum of the junction currents that charge the pillars.
func (c *Chain) TunnelCurrent() float64 {
	var s float64
	for _, v := range c.V {
		s += c.Current(v, c.T)
	}
	return s
}

// deriv writes C dv/dt from KCL into dst.
func (c *Chain) deriv(v, dst []float64) {
	f := c.residual(v)
	for i := range dst {
		dst[i] = f[i] / c.C
	}
}

// energy of the pillar-to-wall capacitors.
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
// capacitor storage, load dissipation and link dissipation:
//
//	EFromJunctions = ΔECap + ELoad + ELinks
//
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
		g := c.Link
		if c.Load > 0 {
			gl := 1 / c.Load
			if gl > g {
				g = gl
			}
		}
		gj := c.Conductance(c.T)
		if gj > g {
			g = gj
		}
		if g == 0 {
			led.ECap1 = led.ECap0
			led.Time = duration
			return led
		}
		// The link pole is the fast one. Stage quadrature on a step of
		// 0.02 RC keeps the ledger inside a part in 10^6 of the stored energy.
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

// powerAt returns load dissipation, link dissipation, and electrical
// power delivered by the tunnel elements (Σ v_i I_i).
func (c *Chain) powerAt(v []float64) [3]float64 {
	var p [3]float64
	if c.Load > 0 && len(v) > 0 {
		p[0] = v[0] * v[0] / c.Load
	}
	for i := 0; i+1 < len(v); i++ {
		dv := v[i] - v[i+1]
		p[1] += c.Link * dv * dv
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
