// Copyright 2026 The CS Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Command cs simulates the chained cavity described by Casimir, Inc.
//
// Public description (casimir.inc/tech): two metal plates about 100 nm
// apart, fixed to a substrate so the Casimir force cannot collapse them,
// electrically tied into one terminal. A line of nano-pillars stands on
// the midplane, tied into the other terminal and isolated from the walls.
// Electrons are supposed to tunnel from the walls onto the pillars more
// often than they tunnel back, because the cavity excludes vacuum modes.
// A load between the two terminals would then carry a continuous current.
//
// The plates being fixed, the Casimir force does no work. This program
// integrates the pillar chain under two closures of the tunnel rates and
// keeps an energy ledger for each.
package main

import (
	"flag"
	"fmt"
	"math"
	"os"
)

func main() {
	gap := flag.Float64("gap", 100e-9, "plate separation of the Casimir cavity")
	barrier := flag.Float64("barrier", 0, "wall-to-pillar tunnel gap; 0 means gap/2, the midplane")
	temp := flag.Float64("temp", 300, "temperature in kelvin")
	segments := flag.Int("segments", 8, "pillar-chain segments")
	side := flag.Float64("side", 50e-9, "pillar cross-section side")
	pitch := flag.Float64("pitch", 200e-9, "pillar pitch")
	chip := flag.Float64("chip", 5e-3, "chip side length")
	alpha := flag.Float64("alpha", 0, "rate ratio α; 0 derives it from the vacuum spectrum")
	duration := flag.Float64("time", 0, "transient length in seconds; 0 picks a few RC times")
	flag.Parse()

	if *gap <= 0 || *temp <= 0 || *segments < 1 || *side <= 0 || *pitch <= 0 || *chip <= 0 {
		fmt.Fprintln(os.Stderr, "gap, temp, segments, side, pitch and chip must be positive")
		os.Exit(1)
	}
	b := *barrier
	if b == 0 {
		b = *gap / 2
	}
	if b <= 0 {
		fmt.Fprintln(os.Stderr, "barrier must be positive")
		os.Exit(1)
	}

	area := *chip * *chip
	nPillar := area / (*pitch * *pitch)
	k := kappa(phiAu)
	nu := phiAu / (2 * math.Pi * hbar) // attempt frequency φ/h
	// Two walls, one pillar: the walls are the same node, so the two
	// barriers are in parallel.
	gammaOne := 2 * tunnelRate(nu, k, b)
	gammaChip := nPillar * gammaOne
	cOne := 2 * eps0 * *side * *side / b
	cChip := nPillar * cOne

	ratio := spectralRatio(*gap, omegaPAu)
	if *alpha > 0 {
		ratio = *alpha
	}

	fmt.Println("Chained Casimir cavity")
	fmt.Println("geometry from casimir.inc: fixed plates, pillar line on the midplane,")
	fmt.Println("walls on one terminal, pillars on the other, load between them.")
	fmt.Println()

	reportCavity(*gap, area)
	fmt.Println()
	reportSpectrum(*gap, ratio, *alpha > 0)
	fmt.Println()
	reportTunnel(b, k, nu, gammaOne, nPillar, gammaChip)

	layer := func(a float64) Chain {
		return Chain{
			Junction: Junction{
				Gamma: gammaChip / float64(*segments),
				Alpha: a,
				C:     cChip / float64(*segments),
			},
			Segments: *segments,
			T:        *temp,
		}
	}

	stored := math.Abs(CasimirEnergyPerArea(*gap) * area)
	fmt.Println()
	fmt.Printf("Chain at the stated barrier, b = %s\n", metres(b))
	runBoth(layer, ratio, *duration, stored)

	// A 50 nm vacuum gap does not tunnel. Repeat the same chip with a 1 nm
	// barrier, which is the distance at which a gold work function still
	// passes an electron, so the chain dynamics are visible.
	const tunneling = 1e-9
	if b > 2*tunneling {
		g1 := 2 * tunnelRate(nu, k, tunneling)
		c1 := 2 * eps0 * *side * *side / tunneling
		short := func(a float64) Chain {
			return Chain{
				Junction: Junction{
					Gamma: nPillar * g1 / float64(*segments),
					Alpha: a,
					C:     nPillar * c1 / float64(*segments),
				},
				Segments: *segments,
				T:        *temp,
			}
		}
		fmt.Println()
		fmt.Println("Same chain with the barrier shortened to 1.000 nm.")
		fmt.Println("This is not the published midplane gap. It is the distance at which tunneling exists.")
		runBoth(short, ratio, *duration, stored)
	}

	fmt.Println()
	reportSpec(area, *gap, *temp, nPillar, nu, k, cOne)
}

func runBoth(layer func(float64) Chain, alpha, duration, stored float64) {
	fmt.Println()
	fmt.Println("Equilibrium chain (detailed balance, α = 1)")
	eq := layer(1)
	eq.Link = linkOf(eq)
	runChain(&eq, duration, stored)

	fmt.Println()
	fmt.Println("Spectral-ratchet chain (α = u_out/u_in)")
	rat := layer(alpha)
	rat.Link = linkOf(rat)
	runChain(&rat, duration, stored)
}

func linkOf(c Chain) float64 {
	// Metal links are a short next to the tunnel resistance. A factor of
	// 200 keeps a visible drop along the chain without a stiff timestep.
	g := c.Conductance(c.T)
	if g == 0 {
		return 1
	}
	return 200 * g
}

func reportCavity(a, area float64) {
	eA := CasimirEnergyPerArea(a)
	p := CasimirPressure(a)
	u := CasimirEnergyDensity(a)
	stored := math.Abs(eA * area)
	check := casimirIntegral(a, 40)
	fmt.Printf("Cavity  a = %s   chip area = %s\n", metres(a), metres2(area))
	fmt.Printf("  pressure              %s   (negative pulls the plates together)\n", pascals(p))
	fmt.Printf("  energy per area       %s\n", joulesPerM2(eA))
	fmt.Printf("  energy density        %s\n", joulesPerM3(u))
	fmt.Printf("  |energy| stored        %s   over the whole chip, from a to infinity\n", joules(stored))
	fmt.Printf("  integral check        rel err %s\n", sci(math.Abs(check-eA)/math.Abs(eA)))
	lambdaT := hbar * c / (kB * 300)
	fmt.Printf("  thermal wavelength    %s at 300 K, so a 100 nm gap is the T = 0 regime\n", metres(lambdaT))
}

func reportSpectrum(a, ratio float64, forced bool) {
	uBare := bareEnergyDensity(omegaPAu)
	uCas := CasimirEnergyDensity(a)
	fmt.Printf("Vacuum spectrum  gold plasma cutoff ω_p = %s rad/s\n", sci(omegaPAu))
	fmt.Printf("  bare zero-point density   %s   (cutoff-dependent, not an observable)\n", joulesPerM3(uBare))
	fmt.Printf("  Casimir deficit           %s   (renormalized, cutoff-independent)\n", joulesPerM3(uCas))
	fmt.Printf("  deficit / bare            %s\n", sci(math.Abs(uCas)/uBare))
	if forced {
		fmt.Printf("  rate ratio α              %s   (set with -alpha)\n", sci(ratio))
	} else {
		fmt.Printf("  rate ratio α = u_out/u_in %s\n", sci(ratio))
	}
	fmt.Println("  QED does not turn this deficit into a DC ratchet. α ≠ 1 is the")
	fmt.Println("  atoll assumption: the walls are stimulated by u_out, the pillars by u_in.")
}

func reportTunnel(b, k, nu, gammaOne, nPillar, gammaChip float64) {
	fmt.Printf("Tunneling  barrier b = %s   κ = %s /nm   attempt ν = φ/h = %s Hz\n",
		metres(b), sci(k*1e-9), sci(nu))
	fmt.Printf("  pillars on the chip       %s\n", sci(nPillar))
	fmt.Printf("  one-way rate per pillar   %s /s   (both walls)\n", sci(gammaOne))
	fmt.Printf("  one-way rate, whole chip  %s /s\n", sci(gammaChip))
	fmt.Printf("  one-way chip current      %s\n", amps(e*gammaChip))
	fmt.Println("  A midplane pillar in a 100 nm cavity sits 50 nm from each wall.")
	fmt.Println("  exp(−2κb) at 50 nm is numerically zero. STM-scale gaps are ~1 nm.")
}

func runChain(c *Chain, duration, stored float64) {
	g := c.Conductance(c.T) * float64(c.Segments)
	voc := c.openCircuitVoltage(c.T)
	fmt.Printf("  segments %d   α = %s   V_oc = %s\n", c.Segments, sci(c.Alpha), volts(voc))
	if c.Gamma == 0 {
		fmt.Println("  no tunnel current at this barrier. The chain sits at 0 V and delivers 0 W.")
		fmt.Println("  The Casimir energy stays in the cavity because the plates cannot move.")
		return
	}
	fmt.Printf("  segment C = %s   segment tunnel G = %s   link G = %s\n",
		farads(c.C), siemens(c.Conductance(c.T)), siemens(c.Link))

	// Open circuit: every pillar should sit at V_oc.
	open := *c
	open.Load = 0
	open.V = nil
	if !open.Steady() {
		fmt.Println("  open-circuit solve did not converge")
		return
	}
	fmt.Printf("  open circuit              contact %s   far end %s\n",
		volts(open.V[0]), volts(open.V[len(open.V)-1]))

	tau := (c.C * float64(c.Segments)) / g
	dur := duration
	if dur <= 0 {
		dur = 8 * tau
	}

	// Detailed balance has a zero steady state. Show a charged chain discharging.
	if math.Abs(voc) < 1e-9 {
		fmt.Printf("  internal resistance       %s\n", ohms(1/g))
		fmt.Println("  steady state is 0 V. A passive load draws no net current.")
		run := *c
		run.Load = 1 / g
		run.init(kB * c.T / e)
		fmt.Printf("  discharge from kT/e       initial capacitor energy %s\n", joules(run.energy(run.V)))
		led := run.Simulate(dur, 0)
		printLedger(led, tau)
		fmt.Println("  α = 1 supplies no energy. Capacitor energy becomes junction heat and load heat.")
		return
	}

	// Matched load from the lumped conductance, then a short scan around it.
	best := scanLoad(c, 1/g)
	fmt.Printf("  matched load             %s\n", ohms(best.Load))
	fmt.Printf("  steady contact voltage   %s\n", volts(best.V[0]))
	fmt.Printf("  steady far-end voltage   %s\n", volts(best.V[len(best.V)-1]))
	fmt.Printf("  load current             %s\n", amps(best.LoadCurrent()))
	fmt.Printf("  tunnel current           %s   (equals the load current)\n", amps(best.TunnelCurrent()))
	fmt.Printf("  load power               %s\n", watts(best.LoadPower()))
	if best.LoadPower() > 0 {
		fmt.Printf("  cavity store at this power   would last %s, and only if the plates could close\n", seconds(stored/best.LoadPower()))
		fmt.Println("  They are fixed, and closing them releases the store once. It does not fund a current.")
	}
	printChain(best)

	run := best
	run.init(0)
	led := run.Simulate(dur, 0)
	printLedger(led, tau)
	fmt.Println("  α ≠ 1 makes the junctions a source. The static Casimir energy does not supply it.")
}

func printLedger(led Ledger, tau float64) {
	fmt.Printf("  transient                 %s   %d steps   RC = %s\n", seconds(led.Time), led.Steps, seconds(tau))
	fmt.Printf("  Δ capacitor energy        %s\n", joules(led.ECap1-led.ECap0))
	fmt.Printf("  energy in the load        %s\n", joules(led.ELoad))
	fmt.Printf("  energy in the links       %s\n", joules(led.ELinks))
	fmt.Printf("  energy from the junctions %s\n", joules(led.EFromJunctions))
	fmt.Printf("  ledger residual           %s\n", joules(led.Unaccounted()))
}

// scanLoad copies the chain, solves the steady state over a decade grid
// around r0, and returns the copy with the largest load power.
func scanLoad(proto *Chain, r0 float64) Chain {
	best := *proto
	best.V = nil
	bestP := -1.0
	for k := -20; k <= 20; k++ {
		trial := *proto
		trial.V = nil
		trial.Load = r0 * math.Pow(10, float64(k)/20)
		if !trial.Steady() {
			continue
		}
		if p := trial.LoadPower(); p > bestP {
			bestP = p
			best = trial
		}
	}
	return best
}

func printChain(c Chain) {
	fmt.Print("  chain V (contact → far end):")
	for i, v := range c.V {
		if i > 0 {
			fmt.Print("  ")
		} else {
			fmt.Print(" ")
		}
		fmt.Print(volts(v))
	}
	fmt.Println()
	if len(c.V) > 1 {
		fmt.Print("  link current toward contact:")
		for i := 0; i+1 < len(c.V); i++ {
			// Electrons flow toward the contact, so the conventional link
			// current LinkCurrent is negative. Print the electron-side
			// current collected from the upstream segments.
			fmt.Printf(" %s", amps(-c.LinkCurrent(i)))
		}
		fmt.Println()
	}
}

// reportSpec scales the published 1.5 V, 25 µA MicroSparc point against
// the cavity energy and against detailed balance.
func reportSpec(area, gap, T, nPillar, nu, k, cOne float64) {
	const (
		vSpec = 1.5
		iSpec = 25e-6
	)
	pSpec := vSpec * iSpec
	stored := math.Abs(CasimirEnergyPerArea(gap) * area)
	fmt.Println("Published chip point: 1.5 V at 25 µA on a 5 mm chip (casimir.inc)")
	fmt.Printf("  simultaneous power        %s\n", watts(pSpec))
	fmt.Printf("  Casimir energy / that power   %s of runtime, then the cavity is empty\n", seconds(stored/pSpec))
	fmt.Println("  The plates are fixed, so that energy is not delivered. It is the work")
	fmt.Println("  the force would do once, if the plates were allowed to close from infinity.")

	// One-way tunneling (reverse rate neglected) at current iSpec needs
	// e · N · 2 · ν · exp(−2κb) = iSpec.
	if nPillar*2*nu > 0 && iSpec < e*nPillar*2*nu {
		b := math.Log(e*nPillar*2*nu/iSpec) / (2 * k)
		fmt.Printf("  barrier for 25 µA one-way    %s   (with this attempt frequency and pitch)\n", metres(b))
	}

	// A single junction at 300 K needs α = exp(eV/kT) to hold 1.5 V open circuit.
	alphaV := math.Exp(e * vSpec / (kB * T))
	fmt.Printf("  α for 1.5 V from one junction  %s   (kT/e = %s)\n", sci(alphaV), volts(kB*T/e))

	// Series stack of spectral-ratchet junctions. Voltage adds, current does not.
	aSpec := spectralRatio(gap, omegaPAu)
	vCell := (kB * T / e) * math.Log(aSpec)
	if vCell > 0 {
		nSeries := vSpec / vCell
		fmt.Printf("  series cells of spectral α for 1.5 V   %s\n", sci(nSeries))
		fmt.Println("  Current stays the one-layer tunnel current, which is zero at a 50 nm barrier.")
	}
	_ = cOne
}

func sci(x float64) string {
	if x == 0 {
		x = 0
	}
	return fmt.Sprintf("%.3e", x)
}

func metres(x float64) string {
	switch {
	case math.Abs(x) >= 1e-3 && math.Abs(x) < 1:
		return fmt.Sprintf("%.3f mm", x*1e3)
	case math.Abs(x) >= 1e-6:
		return fmt.Sprintf("%.3f µm", x*1e6)
	default:
		return fmt.Sprintf("%.3f nm", x*1e9)
	}
}

func metres2(x float64) string { return fmt.Sprintf("%.3f mm²", x*1e6) }

func volts(x float64) string {
	if x == 0 {
		x = 0
	}
	ax := math.Abs(x)
	switch {
	case ax >= 1:
		return fmt.Sprintf("%.4f V", x)
	case ax >= 1e-3:
		return fmt.Sprintf("%.3f mV", x*1e3)
	case ax >= 1e-6:
		return fmt.Sprintf("%.3f µV", x*1e6)
	default:
		return fmt.Sprintf("%.3f nV", x*1e9)
	}
}

func amps(x float64) string {
	if x == 0 {
		x = 0
	}
	ax := math.Abs(x)
	switch {
	case ax >= 1e-3:
		return fmt.Sprintf("%.3f mA", x*1e3)
	case ax >= 1e-6:
		return fmt.Sprintf("%.3f µA", x*1e6)
	case ax >= 1e-9:
		return fmt.Sprintf("%.3f nA", x*1e9)
	case ax >= 1e-12:
		return fmt.Sprintf("%.3f pA", x*1e12)
	default:
		return fmt.Sprintf("%.3e A", x)
	}
}

func watts(x float64) string {
	if x == 0 {
		x = 0
	}
	ax := math.Abs(x)
	switch {
	case ax >= 1e-3:
		return fmt.Sprintf("%.3f mW", x*1e3)
	case ax >= 1e-6:
		return fmt.Sprintf("%.3f µW", x*1e6)
	case ax >= 1e-9:
		return fmt.Sprintf("%.3f nW", x*1e9)
	case ax >= 1e-12:
		return fmt.Sprintf("%.3f pW", x*1e12)
	default:
		return fmt.Sprintf("%.3e W", x)
	}
}

func joules(x float64) string {
	if x == 0 {
		x = 0
	}
	ax := math.Abs(x)
	switch {
	case ax >= 1e-3:
		return fmt.Sprintf("%.3e J", x)
	case ax >= 1e-6:
		return fmt.Sprintf("%.3e mJ", x*1e3)
	case ax >= 1e-15:
		return fmt.Sprintf("%.3e pJ", x*1e12)
	default:
		return fmt.Sprintf("%.3e J", x)
	}
}

func seconds(x float64) string {
	ax := math.Abs(x)
	switch {
	case ax >= 1:
		return fmt.Sprintf("%.3f s", x)
	case ax >= 1e-3:
		return fmt.Sprintf("%.3f ms", x*1e3)
	case ax >= 1e-6:
		return fmt.Sprintf("%.3f µs", x*1e6)
	default:
		return fmt.Sprintf("%.3e s", x)
	}
}

func pascals(x float64) string     { return fmt.Sprintf("%.3f Pa", x) }
func joulesPerM2(x float64) string { return fmt.Sprintf("%.3e J/m²", x) }
func joulesPerM3(x float64) string { return fmt.Sprintf("%.3e J/m³", x) }
func farads(x float64) string      { return fmt.Sprintf("%.3e F", x) }
func siemens(x float64) string     { return fmt.Sprintf("%.3e S", x) }
func ohms(x float64) string {
	if math.Abs(x) >= 1e6 {
		return fmt.Sprintf("%.3f MΩ", x/1e6)
	}
	if math.Abs(x) >= 1e3 {
		return fmt.Sprintf("%.3f kΩ", x/1e3)
	}
	return fmt.Sprintf("%.3f Ω", x)
}
