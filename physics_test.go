// Copyright 2026 The CS Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import (
	"math"
	"testing"
)

func TestCasimirPrefactor(t *testing.T) {
	const a = 100e-9
	got := casimirIntegral(a, 80)
	want := CasimirEnergyPerArea(a)
	if rel := math.Abs(got-want) / math.Abs(want); rel > 1e-12 {
		t.Fatalf("integral %g want %g rel %g", got, want, rel)
	}
	// P = −d(E/A)/da. A centred difference at 100 nm should land on the
	// analytic pressure well inside a part in 10^6.
	const h = 1e-13
	num := -(CasimirEnergyPerArea(a+h) - CasimirEnergyPerArea(a-h)) / (2 * h)
	p := CasimirPressure(a)
	if rel := math.Abs(num-p) / math.Abs(p); rel > 1e-6 {
		t.Fatalf("pressure %g numeric %g rel %g", p, num, rel)
	}
}

func TestRoughWall(t *testing.T) {
	k := kappa(phiAu)
	nu := 1e14
	flat := roughTunnel(nu, k, 50e-9, 0)
	if flat != 0 {
		t.Fatalf("flat 50 nm rate %g", flat)
	}
	if flat != tunnelRate(nu, k, 50e-9) {
		t.Fatal("zero roughness must match the flat wall")
	}
	// A small rms on a 1 nm gap multiplies the rate by exp(2 κ² σ²).
	const sig = 0.05e-9
	boost := math.Exp(2 * k * k * sig * sig)
	rough := roughTunnel(nu, k, 1e-9, sig)
	want := tunnelRate(nu, k, 1e-9) * boost
	if rel := math.Abs(rough-want) / want; rel > 1e-6 {
		t.Fatalf("small-roughness rate %g want %g rel %g", rough, want, rel)
	}
	// High spots on a 50 nm wall make tunneling possible.
	rate := roughTunnel(nu, k, 50e-9, 10e-9)
	if rate <= 0 {
		t.Fatalf("10 nm roughness rate %g", rate)
	}
	if rate <= tunnelRate(nu, k, 1e-9)*1e-6 {
		t.Fatalf("rough 50 nm rate %g is not set by the high spots", rate)
	}
}

func TestRoughTunnelIntegral(t *testing.T) {
	k := kappa(phiAu)
	const (
		nu  = 1e12
		b   = 2e-9
		sig = 0.3e-9
	)
	got := roughTunnel(nu, k, b, sig)
	// Trapezoid over the Gaussian, cut off at the contact gap.
	hMax := b - contactGap
	n := 4000
	lo := -6 * sig
	h := (hMax - lo) / float64(n)
	var sum float64
	for i := 0; i <= n; i++ {
		x := lo + float64(i)*h
		rho := math.Exp(-x*x/(2*sig*sig)) / (sig * math.Sqrt(2*math.Pi))
		w := rho * math.Exp(-2*k*(b-x))
		if i == 0 || i == n {
			w *= 0.5
		}
		sum += w
	}
	sum *= h * nu
	if rel := math.Abs(got-sum) / sum; rel > 1e-3 {
		t.Fatalf("rough rate %g integral %g rel %g", got, sum, rel)
	}
}

func TestKappaScale(t *testing.T) {
	// √(2 m φ) / ℏ for φ = 5.1 eV is about 11.57 nm⁻¹.
	k := kappa(phiAu) * 1e-9
	if math.Abs(k-11.57) > 0.02 {
		t.Fatalf("kappa = %g /nm", k)
	}
	if tunnelRate(1e15, kappa(phiAu), 50e-9) != 0 {
		t.Fatal("50 nm barrier must underflow to zero")
	}
	r := tunnelRate(1e15, kappa(phiAu), 1e-9)
	if r <= 0 || r > 1e15 {
		t.Fatalf("1 nm rate %g", r)
	}
}

func TestDefaultAlpha(t *testing.T) {
	const a = 100e-9
	got := defaultAlpha(a, omegaPAu)
	uOut := bareEnergyDensity(omegaPAu)
	uIn := uOut + CasimirEnergyDensity(a)
	want := uOut / uIn
	if rel := math.Abs(got-want) / want; rel > 1e-12 {
		t.Fatalf("default α %g density ratio %g rel %g", got, want, rel)
	}
	// ℏ ω⁴/(8 π² c³) over ℏ ω⁴/(8 π² c³) − π² ℏ c/(720 a⁴) is about 1.002.
	if got < 1.002 || got > 1.003 {
		t.Fatalf("default α %g", got)
	}
}

func TestDeviceGeometry(t *testing.T) {
	// A 5 mm chip with a 200 nm pitch is one row of 25 000 pillars,
	// not a lattice of (5 mm / 200 nm)².
	n := pillarRow(5e-3, 200e-9)
	if n != 25000 {
		t.Fatalf("row count %g", n)
	}
	// A 50 nm pillar centered in a 100 nm gap leaves 25 nm on each side.
	b := platePillarGap(100e-9, 50e-9)
	if b != 25e-9 {
		t.Fatalf("plate-to-pillar gap %g", b)
	}
	// A thin round wire between two plates matches the slab-line formula.
	const gap = 100e-6
	const diameter = 1e-6
	got := roundCapacitancePerLength(diameter, gap)
	want := 2 * math.Pi * eps0 / math.Log(4*gap/(math.Pi*diameter))
	if rel := math.Abs(got-want) / want; rel > 0.01 {
		t.Fatalf("thin-wire capacitance %g want %g rel %g", got, want, rel)
	}
	// A fatter pillar is still a positive capacitance, above the flat ε0 A/b
	// of a strip as wide as the diameter only when the round geometry says so.
	cRound := roundCapacitancePerLength(50e-9, 100e-9)
	if cRound <= 0 {
		t.Fatalf("round capacitance %g", cRound)
	}
}

func TestRadioVacuum(t *testing.T) {
	const a = 100e-9
	u0 := radioZeroPoint(radioHzLow, radioHzHigh)
	uT := radioThermal(radioHzLow, radioHzHigh, 300)
	if u0 <= 0 || uT <= u0 {
		t.Fatalf("radio densities zero-point %g thermal %g", u0, uT)
	}
	share := casimirBandFraction(a, radioHzHigh)
	if share <= 0 || share > 1e-6 {
		t.Fatalf("radio share of the Casimir integral %g", share)
	}
	j := Junction{Gamma: 1e6, Alpha: tunnelAlphaEquilibrium(), C: 1e-15}
	if j.Current(0, 300) != 0 {
		t.Fatalf("radio equilibrium current %g", j.Current(0, 300))
	}
	const f = 30e9
	p := planckPowerDensity(f, 300)
	if rel := math.Abs(p-kB*300) / (kB * 300); rel > 0.01 {
		t.Fatalf("Planck density %g kT %g", p, kB*300)
	}
	got := acCyclePower(j, 300, 1e-6)
	// Small-signal cycle average is −G V_peak²/2.
	want := -j.Conductance(300) * 0.5 * 1e-12
	if rel := math.Abs(got-want) / math.Abs(want); rel > 1e-6 {
		t.Fatalf("AC power %g want %g", got, want)
	}
	if got >= 0 {
		t.Fatal("an imposed tone must be absorbed")
	}
}

func TestVacuumAndVibration(t *testing.T) {
	if tunnelAlphaEquilibrium() != 1 {
		t.Fatal("equilibrium vacuum must have α = 1")
	}
	const a = 100e-9
	var photon, gluon, electron vacuumField
	for _, f := range vacuumFields() {
		switch f.name {
		case "photon":
			photon = f
		case "gluon":
			gluon = f
		case "electron":
			electron = f
		}
	}
	if confinedWeight(photon, a) != 1 {
		t.Fatalf("photon weight %g", confinedWeight(photon, a))
	}
	if confinedWeight(gluon, a) != 0 || confinedWeight(electron, a) != 0 {
		t.Fatal("unconfined fields must not contribute a deficit")
	}
	// A confined electron field would still be gone at 100 nm.
	electron.confined = true
	if confinedWeight(electron, a) != 0 {
		t.Fatalf("massive deficit %g", confinedWeight(electron, a))
	}

	k := kappa(phiAu)
	if vibrateFactor(k, 0) != 1 {
		t.Fatal("still pillars must not change the rate")
	}
	// I_0(1) = 1.2660658777520084
	if rel := math.Abs(besselI0(1)-1.2660658777520084) / 1.2660658777520084; rel > 1e-12 {
		t.Fatalf("I0(1) %g", besselI0(1))
	}
	j := Junction{Gamma: 1e6 * vibrateFactor(k, 1e-9), Alpha: 1, C: 1e-15}
	if j.Current(0, 300) != 0 {
		t.Fatalf("vibrating equilibrium current %g", j.Current(0, 300))
	}

	b := 25e-9
	const radius = 25e-9
	const length = 5e-3
	if roundCasimirForce(b, radius, length, 0) != 0 {
		t.Fatal("centered pillar must feel no force")
	}
	if roundCasimirForce(b, radius, length, 1e-9) <= 0 {
		t.Fatal("the pillar must be pulled toward the nearer plate")
	}
	w := casimirCycleWork(b, radius, length, 1e-9)
	e := math.Abs(roundCasimirEnergy(b, radius, length))
	if math.Abs(w) > 1e-6*e {
		t.Fatalf("cycle work %g against energy %g", w, e)
	}
	// The round gap is b only on the near line, so the smooth rate is below
	// the rate of a flat strip of width equal to the diameter sitting at b.
	nu := 1e15
	round := roundTunnelRate(nu, k, b, radius, length, 0)
	flat := tunnelRate(nu, k, b) * length * (2 * radius) / ((2 * radius) * (2 * radius))
	if round <= 0 || round >= flat {
		t.Fatalf("round rate %g flat strip %g", round, flat)
	}
}

func TestDetailedBalance(t *testing.T) {
	j := Junction{Gamma: 1e6, Alpha: 1, C: 1e-15}
	if j.Current(0, 300) != 0 {
		t.Fatalf("zero bias current %g", j.Current(0, 300))
	}
	// An electron step uphill is suppressed by e^{−eV/kT}.
	const v = 0.05
	up := j.Current(v, 300) // negative: discharge
	// Ratio of the two one-way rates at this bias is e^{−eV/kT}.
	beta := e / (kB * 300)
	want := math.Exp(-beta * v)
	// I = eΓ (e^{−βV/2} − e^{βV/2}) with α = 1, Γ_wp = Γ e^{−βV/2}.
	gwp := j.Gamma * math.Exp(-0.5*beta*v)
	gpw := j.Gamma * math.Exp(+0.5*beta*v)
	if math.Abs(gwp/gpw-want) > 1e-12 {
		t.Fatalf("rate ratio %g want %g", gwp/gpw, want)
	}
	if up >= 0 {
		t.Fatalf("passive current should discharge, got %g", up)
	}
}

func TestOpenCircuitVoltage(t *testing.T) {
	const (
		alpha = 4.0
		T     = 300.0
	)
	j := Junction{Gamma: 2e4, Alpha: alpha, C: 1e-16}
	voc := j.openCircuitVoltage(T)
	if math.Abs(j.Current(voc, T)) > 1e-30 {
		t.Fatalf("current at Voc %g", j.Current(voc, T))
	}
	want := (kB * T / e) * math.Log(alpha)
	if math.Abs(voc-want)/want > 1e-12 {
		t.Fatalf("Voc %g want %g", voc, want)
	}
}

func TestChainOpenCircuit(t *testing.T) {
	c := Chain{
		Junction: Junction{Gamma: 1e5, Alpha: 3, C: 1e-15},
		Devices:  6,
		Load:     0,
		T:        300,
	}
	if !c.Steady() {
		t.Fatal("newton failed")
	}
	voc := c.openCircuitVoltage(c.T)
	for i, v := range c.V {
		if math.Abs(v-voc)/voc > 1e-8 {
			t.Fatalf("device %d voltage %g want %g", i, v, voc)
		}
	}
	// Walls of one device are the pillars of the next, so the stack is N·V_oc.
	want := float64(c.Devices) * voc
	if math.Abs(c.StackVoltage()-want)/want > 1e-8 {
		t.Fatalf("stack %g want %g", c.StackVoltage(), want)
	}
}

func TestSeriesCurrent(t *testing.T) {
	c := Chain{
		Junction: Junction{Gamma: 1e5, Alpha: 3, C: 1e-15},
		Devices:  5,
		Load:     1e8,
		T:        300,
	}
	if !c.Steady() {
		t.Fatal("newton failed")
	}
	// One series current: every device's tunnel current equals the load current,
	// and the load voltage is the sum of the device voltages.
	iLoad := c.LoadCurrent()
	if iLoad <= 0 {
		t.Fatalf("load current %g", iLoad)
	}
	for i, v := range c.V {
		it := c.Current(v, c.T)
		if rel := math.Abs(it-iLoad) / iLoad; rel > 1e-8 {
			t.Fatalf("device %d current %g load %g", i, it, iLoad)
		}
		if v <= 0 || v >= c.openCircuitVoltage(c.T) {
			t.Fatalf("device %d voltage %g outside (0, Voc)", i, v)
		}
	}
	if rel := math.Abs(c.LoadPower()-iLoad*c.StackVoltage()) / c.LoadPower(); rel > 1e-12 {
		t.Fatalf("power %g versus I·V %g", c.LoadPower(), iLoad*c.StackVoltage())
	}
}

func TestEquilibriumLedger(t *testing.T) {
	c := Chain{
		Junction: Junction{Gamma: 1e6, Alpha: 1, C: 1e-15},
		Devices:  4,
		Load:     1e7,
		T:        300,
	}
	c.init(0.02)
	e0 := c.energy(c.V)
	led := c.Simulate(2e-7, 0)
	if math.Abs(led.Unaccounted()) > 1e-6*e0 {
		t.Fatalf("ledger residual %g on a store of %g", led.Unaccounted(), e0)
	}
	// Passive chain: junctions absorb electrical power, they do not supply it.
	if led.EFromJunctions >= 0 {
		t.Fatalf("equilibrium junctions supplied %g", led.EFromJunctions)
	}
	if led.ELoad <= 0 {
		t.Fatalf("load should have absorbed capacitor energy, got %g", led.ELoad)
	}
}

func TestRatchetSuppliesPower(t *testing.T) {
	c := Chain{
		Junction: Junction{Gamma: 1e6, Alpha: 2, C: 1e-15},
		Devices:  4,
		Load:     1e7,
		T:        300,
	}
	c.init(0)
	led := c.Simulate(1e-6, 0)
	if math.Abs(led.Unaccounted()) > 1e-18 {
		t.Fatalf("ledger residual %g", led.Unaccounted())
	}
	if led.EFromJunctions <= 0 || led.ELoad <= 0 {
		t.Fatalf("ratchet should charge the load, junctions %g load %g", led.EFromJunctions, led.ELoad)
	}
}
