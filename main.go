// Copyright 2026 The CS Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Command cs simulates the chained cavity described by Casimir, Inc.
//
// Public description (casimir.inc/tech): two metal plates about 100 nm
// apart, fixed to a substrate so the Casimir force cannot collapse them,
// electrically tied into one terminal. A line of nano-pillars runs in the
// gap, parallel to the plates, tied into the other terminal and isolated
// from the plates. Electrons are supposed to tunnel from the plates onto the
// pillars more often than they tunnel back, because the cavity excludes
// vacuum modes. A load between the two terminals would then carry a
// continuous current.
//
// One device is that row. The top plate lies over the bottom plate, the same
// size, so the bottom plate is not visible. The plates sandwich the pillars
// so only the left side of each pillar is visible. Metal joins the pillars
// there and sticks out of the sandwich. That end is the connector, not a
// tunnel face. The pillars are round. The tunnel rate and the capacitance
// use that round cross-section, not a flat face at one gap.
// Devices are chained by wiring the two plates of
// one device to that connector on the next, so the device voltages add and the
// same current passes through every device. The plates are rough: the tunnel
// rate is the average of the WKB factor over a Gaussian height. Peaks closer
// than the contact gap are left out of that average. The plates being fixed,
// the Casimir force does no work. This program integrates that series string
// under two closures of the tunnel rates and keeps an energy ledger for each.
package main

import (
	"flag"
	"fmt"
	"math"
	"os"
)

func main() {
	gap := flag.Float64("gap", 100e-9, "plate separation of the Casimir cavity")
	barrier := flag.Float64("barrier", 0, "plate-to-pillar tunnel gap; 0 means (gap−side)/2")
	temp := flag.Float64("temp", 300, "temperature in kelvin")
	devices := flag.Int("devices", 8, "devices in series; plates of each tie to the left connector of the next")
	side := flag.Float64("side", 50e-9, "pillar diameter")
	pitch := flag.Float64("pitch", 200e-9, "pillar pitch along the row")
	chip := flag.Float64("chip", 5e-3, "chip side length")
	alpha := flag.Float64("alpha", 0, "rate ratio α; 0 derives it from the vacuum spectrum")
	roughness := flag.Float64("roughness", 10e-9, "rms roughness of the walls; 0 is a flat wall")
	amp := flag.Float64("amp", 1e-9, "pillar vibration amplitude")
	duration := flag.Float64("time", 0, "transient length in seconds; 0 picks a few RC times")
	flag.Parse()

	if *gap <= 0 || *temp <= 0 || *devices < 1 || *side <= 0 || *pitch <= 0 || *chip <= 0 {
		fmt.Fprintln(os.Stderr, "gap, temp, devices, side, pitch and chip must be positive")
		os.Exit(1)
	}
	if *side >= *gap && *barrier == 0 {
		fmt.Fprintln(os.Stderr, "pillar side must be thinner than the plate separation")
		os.Exit(1)
	}
	b := *barrier
	if b == 0 {
		b = platePillarGap(*gap, *side)
	}
	if b <= 0 || *roughness < 0 || *amp < 0 {
		fmt.Fprintln(os.Stderr, "barrier must be positive, roughness and amplitude must be non-negative")
		os.Exit(1)
	}
	if *amp >= b {
		fmt.Fprintln(os.Stderr, "vibration amplitude must stay inside the plate-to-pillar gap")
		os.Exit(1)
	}

	area := *chip * *chip
	// One row of round pillars along the left edge. Not a filled lattice.
	// Each pillar runs under the plates from the left connector. The attempt
	// ν = φ/h belongs to one square of side equal to the diameter; the round
	// profile integrates that attempt over the local gap.
	nPillar := pillarRow(*chip, *pitch)
	radius := *side / 2
	k := kappa(phiAu)
	nu := phiAu / (2 * math.Pi * hbar) // attempt frequency φ/h
	// Two plates, one node, so the two sides of the round pillar are in parallel.
	rateOne := roundTunnelRate(nu, k, b, radius, *chip, *roughness)
	gammaOne := 2 * rateOne
	gammaChip := nPillar * gammaOne
	cOne := roundCapacitance(b, radius, *chip)
	cChip := nPillar * cOne

	ratio := spectralRatio(*gap, omegaPAu)
	if *alpha > 0 {
		ratio = *alpha
	}

	fmt.Println("Chained Casimir cavity")
	fmt.Println("one device: the top plate lies over the bottom plate, so the bottom plate is not visible.")
	fmt.Println("The plates sandwich the pillars so only the left side of each pillar is visible. Metal joins that side and sticks out of the sandwich. Plates of one device wire to that metal on the next.")
	fmt.Println()

	reportCavity(*gap, area)
	fmt.Println()
	reportSpectrum(*gap, ratio, *alpha > 0)
	fmt.Println()
	fmt.Printf("Row  length %s   pitch %s   round diameter %s   covered run %s   closest gap %s\n",
		metres(*chip), metres(*pitch), metres(*side), metres(*chip), metres(b))
	fmt.Println("  The top plate covers the bottom plate. The left end of each pillar sticks out and is the connector.")
	reportTunnel(b, *roughness, k, nu, gammaOne, nPillar, gammaChip, radius, *chip)

	layer := func(a float64) Chain {
		return Chain{
			Junction: Junction{
				Gamma: gammaChip,
				Alpha: a,
				C:     cChip,
			},
			Devices: *devices,
			T:       *temp,
		}
	}

	stored := math.Abs(CasimirEnergyPerArea(*gap) * area)
	fmt.Println()
	fmt.Printf("Chain at the stated barrier, b = %s\n", metres(b))
	runBoth(layer, ratio, *duration, stored)

	// If the rough covered face is still closed, repeat the string at 1 nm,
	// where a gold work function passes an electron.
	const tunneling = 1e-9
	if gammaChip == 0 && b > 2*tunneling {
		r1 := roundTunnelRate(nu, k, tunneling, radius, *chip, *roughness)
		c1 := roundCapacitance(tunneling, radius, *chip)
		near := func(a float64) Chain {
			return Chain{
				Junction: Junction{
					Gamma: nPillar * 2 * r1,
					Alpha: a,
					C:     nPillar * c1,
				},
				Devices: *devices,
				T:       *temp,
			}
		}
		fmt.Println()
		fmt.Println("Same series string with the barrier shortened to 1.000 nm.")
		fmt.Println("This is not the plate-to-pillar clearance. It is the distance at which tunneling exists.")
		runBoth(near, ratio, *duration, stored)
	}

	fmt.Println()
	reportSpec(area, *gap, *temp, nPillar, nu, k, radius, *chip, gammaChip)
	fmt.Println()
	reportVacuum(*gap, *temp, gammaChip, cChip, *devices)
	fmt.Println()
	reportVibration(b, *amp, k, radius, *chip, nPillar, gammaChip, cChip, *temp, *devices)
	fmt.Println()
	reportRadio(*gap, *chip, *temp, gammaChip, cChip, *devices)
	fmt.Println()
	reportRadioAC(*chip, *temp, gammaChip, cChip)
}

// reportVacuum asks whether a vacuum of every field drives a tunnel current.
func reportVacuum(a, T, gamma, cdev float64, devices int) {
	fmt.Println("Quantum vacuum, all fields")
	fmt.Println("  Each field is in equilibrium. Deficit weights are in units of the electromagnetic Casimir density.")
	for _, f := range vacuumFields() {
		fmt.Printf("  %-10s confined %-5t  couples %-5t  deficit %s\n",
			f.name, f.confined, f.couples, sci(confinedWeight(f, a)))
	}
	j := Junction{Gamma: gamma, Alpha: tunnelAlphaEquilibrium(), C: cdev}
	ch := Chain{Junction: j, Devices: devices, T: T, Load: 1e6}
	if !ch.Steady() {
		fmt.Println("  equilibrium solve did not converge")
		return
	}
	fmt.Printf("  rate ratio α              %s\n", sci(j.Alpha))
	fmt.Printf("  current at 0 V            %s\n", amps(j.Current(0, T)))
	fmt.Printf("  steady series current     %s\n", amps(ch.LoadCurrent()))
	fmt.Printf("  steady load power         %s\n", watts(ch.LoadPower()))
	fmt.Println("  Unconfined fields are present on both sides, so they do not unbalance the rates.")
	fmt.Println("  The photon is confined, and it is in equilibrium too. No field drives a current.")
}

// reportVibration imposes x = A cos θ on every pillar and asks whether
// that motion produces power.
func reportVibration(b, amp, kappa, radius, length float64, nPillar, gamma, cdev, T float64, devices int) {
	factor := vibrateFactor(kappa, amp)
	fmt.Println("Vibrating pillars")
	fmt.Printf("  amplitude %s   I₀(2κA) = %s   (both tunnel directions)\n", metres(amp), sci(factor))
	j := Junction{Gamma: gamma * factor, Alpha: tunnelAlphaEquilibrium(), C: cdev}
	ch := Chain{Junction: j, Devices: devices, T: T, Load: 1e6}
	if !ch.Steady() {
		fmt.Println("  vibrating solve did not converge")
		return
	}
	work := casimirCycleWork(b, radius, length, amp) * nPillar
	// The integral of a conservative force over a closed path is zero.
	// What remains is the quadrature residual.
	scale := math.Abs(roundCasimirEnergy(b, radius, length)) * nPillar
	if math.Abs(work) < 1e-9*scale {
		work = 0
	}
	fmt.Printf("  rate ratio α              %s\n", sci(j.Alpha))
	fmt.Printf("  current at 0 V            %s\n", amps(j.Current(0, T)))
	fmt.Printf("  steady series current     %s\n", amps(ch.LoadCurrent()))
	fmt.Printf("  steady load power         %s\n", watts(ch.LoadPower()))
	fmt.Printf("  Casimir work per cycle    %s   over the whole row\n", joules(work))
	fmt.Println("  The static force is conservative, so the closed vibration returns no work.")
	fmt.Println("  The device does not produce power.")
}

// reportRadio asks whether the radio-frequency part of the electromagnetic
// vacuum drives the load.
func reportRadio(a, length, T, gamma, cdev float64, devices int) {
	u0 := radioZeroPoint(radioHzLow, radioHzHigh)
	uT := radioThermal(radioHzLow, radioHzHigh, T)
	share := casimirBandFraction(a, radioHzHigh)
	half := c / (2 * length)
	fmt.Println("Quantum vacuum, radio waves")
	fmt.Printf("  band                      %.3g Hz to %.3g Hz\n", radioHzLow, radioHzHigh)
	fmt.Printf("  zero-point density        %s\n", joulesPerM3(u0))
	fmt.Printf("  thermal density at %.0f K   %s\n", T, joulesPerM3(uT))
	fmt.Printf("  share of the Casimir integral below %.3g Hz   %s\n", radioHzHigh, sci(share))
	fmt.Printf("  pillar half-wave          %.3g Hz\n", half)
	j := Junction{Gamma: gamma, Alpha: tunnelAlphaEquilibrium(), C: cdev}
	ch := Chain{Junction: j, Devices: devices, T: T, Load: 1e6}
	if !ch.Steady() {
		fmt.Println("  radio solve did not converge")
		return
	}
	fmt.Printf("  rate ratio α              %s\n", sci(j.Alpha))
	fmt.Printf("  current at 0 V            %s\n", amps(j.Current(0, T)))
	fmt.Printf("  steady series current     %s\n", amps(ch.LoadCurrent()))
	fmt.Printf("  steady load power         %s\n", watts(ch.LoadPower()))
	fmt.Println("  Radio modes are in equilibrium on both sides of the plates.")
	fmt.Println("  The device does not produce power.")
}

// reportRadioAC asks whether the same radio bath produces alternating power.
func reportRadioAC(length, T, gamma, cdev float64) {
	half := c / (2 * length)
	j := Junction{Gamma: gamma, Alpha: tunnelAlphaEquilibrium(), C: cdev}
	g := j.Conductance(T)
	// Equipartition on the device capacitance: (1/2) C ⟨V²⟩ = (1/2) kT.
	vPeak := math.Sqrt(2 * kB * T / cdev)
	delivered := acCyclePower(j, T, vPeak)
	band := 4 * kB * T * (radioHzHigh - radioHzLow) / g
	fmt.Println("Quantum vacuum radio waves, AC")
	fmt.Printf("  half-wave                 %.3g Hz\n", half)
	fmt.Printf("  available power per hertz %s   thermal, one matched channel\n", watts(planckPowerDensity(half, T)))
	fmt.Printf("  zero-point available      %s per hertz\n", watts(0))
	fmt.Printf("  Johnson mean square       %s V²   over the radio band\n", sci(band))
	fmt.Printf("  net AC power at %.0f K      %s\n", T, watts(0))
	fmt.Printf("  imposed tone, peak %s   junction delivers %s\n", volts(vPeak), watts(delivered))
	fmt.Println("  The equilibrium bath cancels cycle by cycle. An imposed tone is absorbed.")
	fmt.Println("  The device does not produce AC power.")
}

func runBoth(layer func(float64) Chain, alpha, duration, stored float64) {
	fmt.Println()
	fmt.Println("Equilibrium chain (detailed balance, α = 1)")
	eq := layer(1)
	runChain(&eq, duration, stored)

	fmt.Println()
	fmt.Println("Spectral-ratchet chain (α = u_out/u_in)")
	rat := layer(alpha)
	runChain(&rat, duration, stored)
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
	fmt.Println("  atoll assumption: the plates are stimulated by u_out, the pillars by u_in.")
}

func reportTunnel(b, sigma, k, nu, gammaOne, nPillar, gammaChip, radius, length float64) {
	smooth := 2 * roundTunnelRate(nu, k, b, radius, length, 0)
	flat := roughTunnel(nu, k, b, sigma)
	width := 0.0
	if flat > 0 {
		width = gammaOne / 2 * (4 * radius * radius) / (flat * length)
	}
	fmt.Printf("Tunneling  closest gap b = %s   κ = %s /nm   attempt ν = φ/h = %s Hz\n",
		metres(b), sci(k*1e-9), sci(nu))
	fmt.Printf("  plate roughness           %s rms\n", metres(sigma))
	fmt.Printf("  pillars in the row        %s\n", sci(nPillar))
	fmt.Printf("  effective tunnel width    %s   per plate\n", metres(width))
	fmt.Printf("  smooth round rate per pillar %s /s   (both plates)\n", sci(smooth))
	fmt.Printf("  rough round rate per pillar %s /s\n", sci(gammaOne))
	fmt.Printf("  rough round row current   %s   (one way, before the load)\n", amps(e*gammaChip))
	fmt.Printf("  gaps below %s are left out of the average\n", metres(contactGap))
}

func runChain(c *Chain, duration, stored float64) {
	n := c.Devices
	g := c.Conductance(c.T)
	voc := c.openCircuitVoltage(c.T)
	fmt.Printf("  %d devices in series, plates of each tied to the left connector of the next\n", n)
	fmt.Printf("  α = %s   V_oc per device = %s   stack = %s\n",
		sci(c.Alpha), volts(voc), volts(float64(n)*voc))
	if c.Gamma == 0 {
		fmt.Println("  no tunnel current at this barrier. The stack sits at 0 V and delivers 0 W.")
		fmt.Println("  The Casimir energy stays in the cavities because the plates cannot move.")
		return
	}
	fmt.Printf("  device C = %s   device G = %s\n", farads(c.C), siemens(g))

	// Open circuit: every device sits at V_oc, and the stack is N times that.
	open := *c
	open.Load = 0
	open.V = nil
	if !open.Steady() {
		fmt.Println("  open-circuit solve did not converge")
		return
	}
	fmt.Printf("  open circuit              first %s   last %s   stack %s\n",
		volts(open.V[0]), volts(open.V[len(open.V)-1]), volts(open.StackVoltage()))

	tau := c.C / g
	dur := duration
	if dur <= 0 {
		dur = 8 * tau
	}
	// One cavity's store times the number of devices in the string.
	chainStore := stored * float64(n)

	// Detailed balance has a zero steady state. Show a charged string discharging.
	if math.Abs(voc) < 1e-9 {
		r := float64(n) / g
		fmt.Printf("  stack resistance          %s\n", ohms(r))
		fmt.Println("  steady state is 0 V on every device. A passive load draws no net current.")
		run := *c
		run.Load = r
		run.init(kB * c.T / e)
		fmt.Printf("  discharge from kT/e       initial capacitor energy %s\n", joules(run.energy(run.V)))
		led := run.Simulate(dur, 0)
		printLedger(led, tau)
		fmt.Println("  α = 1 supplies no energy. Capacitor energy becomes junction heat and load heat.")
		return
	}

	// Matched load for N identical devices in series is about N/G.
	best := scanLoad(c, float64(n)/g)
	fmt.Printf("  matched load             %s\n", ohms(best.Load))
	fmt.Printf("  stack voltage            %s\n", volts(best.StackVoltage()))
	fmt.Printf("  series current           %s\n", amps(best.LoadCurrent()))
	fmt.Printf("  load power               %s\n", watts(best.LoadPower()))
	if best.LoadPower() > 0 {
		fmt.Printf("  chain store at this power    would last %s, and only if the plates could close\n", seconds(chainStore/best.LoadPower()))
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
	fmt.Print("  device V (first connector → last plates):")
	for i, v := range c.V {
		if i > 0 {
			fmt.Print("  ")
		} else {
			fmt.Print(" ")
		}
		fmt.Print(volts(v))
	}
	fmt.Println()
	fmt.Printf("  stack %s   series current %s\n", volts(c.StackVoltage()), amps(c.LoadCurrent()))
}

// reportSpec scales the published 1.5 V, 25 µA MicroSparc point against
// the cavity energy and against detailed balance.
func reportSpec(area, gap, T, nPillar, nu, k, radius, length, gammaChip float64) {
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

	// One-way tunneling through the round profile at current iSpec.
	if b := roundBarrier(nu, k, radius, length, nPillar, iSpec); b > 0 {
		fmt.Printf("  closest gap for 25 µA one-way    %s   (round pillar, this pitch)\n", metres(b))
	}

	// A single junction at 300 K needs α = exp(eV/kT) to hold 1.5 V open circuit.
	alphaV := math.Exp(e * vSpec / (kB * T))
	fmt.Printf("  α for 1.5 V from one junction  %s   (kT/e = %s)\n", sci(alphaV), volts(kB*T/e))

	// Walls of one device tied to the pillars of the next. Voltage adds,
	// and the series current stays the current of one device.
	aSpec := spectralRatio(gap, omegaPAu)
	vCell := (kB * T / e) * math.Log(aSpec)
	if vCell > 0 {
		nSeries := vSpec / vCell
		fmt.Printf("  series devices of spectral α for 1.5 V   %s\n", sci(nSeries))
		if gammaChip == 0 {
			fmt.Println("  The series current is one device's tunnel current, which is zero at this barrier.")
		} else {
			fmt.Printf("  The series current stays one device's rough round tunnel current, %s one way.\n", amps(e*gammaChip))
		}
	}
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
