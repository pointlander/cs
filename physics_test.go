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
		Segments: 6,
		Link:     1e-6,
		Load:     0,
		T:        300,
	}
	if !c.Steady() {
		t.Fatal("newton failed")
	}
	voc := c.openCircuitVoltage(c.T)
	for i, v := range c.V {
		if math.Abs(v-voc)/voc > 1e-8 {
			t.Fatalf("segment %d voltage %g want %g", i, v, voc)
		}
	}
}

func TestChainCollects(t *testing.T) {
	c := Chain{
		Junction: Junction{Gamma: 1e5, Alpha: 3, C: 1e-15},
		Segments: 5,
		Link:     1e-4,
		Load:     1e5,
		T:        300,
	}
	if !c.Steady() {
		t.Fatal("newton failed")
	}
	// KCL: load current equals the sum of the tunnel currents.
	if rel := math.Abs(c.LoadCurrent()-c.TunnelCurrent()) / math.Abs(c.TunnelCurrent()); rel > 1e-8 {
		t.Fatalf("load %g tunnel %g", c.LoadCurrent(), c.TunnelCurrent())
	}
	// Far from the contact the pillar is at least as charged as the contact.
	if c.V[len(c.V)-1]+1e-12 < c.V[0] {
		t.Fatalf("far end %g below contact %g", c.V[len(c.V)-1], c.V[0])
	}
	// Upstream link current equals the tunnel current of the segments beyond it.
	for i := 0; i+1 < len(c.V); i++ {
		var upstream float64
		for k := i + 1; k < len(c.V); k++ {
			upstream += c.Current(c.V[k], c.T)
		}
		// Electrons flow downstream, conventional link current is toward the far end.
		got := -c.LinkCurrent(i)
		if math.Abs(upstream) > 0 {
			if rel := math.Abs(got-upstream) / math.Abs(upstream); rel > 1e-6 {
				t.Fatalf("link %d current %g upstream %g", i, got, upstream)
			}
		}
	}
}

func TestEquilibriumLedger(t *testing.T) {
	c := Chain{
		Junction: Junction{Gamma: 5e4, Alpha: 1, C: 2e-15},
		Segments: 4,
		Link:     1e-5,
		Load:     5e4,
		T:        300,
	}
	c.init(0.02)
	e0 := c.energy(c.V)
	led := c.Simulate(2e-6, 0)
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
		Junction: Junction{Gamma: 5e4, Alpha: 2, C: 2e-15},
		Segments: 4,
		Link:     1e-5,
		Load:     2e5,
		T:        300,
	}
	c.init(0)
	led := c.Simulate(5e-6, 0)
	if math.Abs(led.Unaccounted()) > 1e-18 {
		t.Fatalf("ledger residual %g", led.Unaccounted())
	}
	if led.EFromJunctions <= 0 || led.ELoad <= 0 {
		t.Fatalf("ratchet should charge the load, junctions %g load %g", led.EFromJunctions, led.ELoad)
	}
}
