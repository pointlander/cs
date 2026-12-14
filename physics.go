// Copyright 2026 The CS Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import "math"

// SI constants. The metal is gold, the usual Casimir-cavity electrode:
// work function 5.1 eV, plasma frequency 9 eV.
const (
	hbar = 1.054571817e-34
	c    = 2.99792458e8
	kB   = 1.380649e-23
	e    = 1.602176634e-19
	mEle = 9.1093837015e-31
	eps0 = 8.8541878128e-12

	phiAu = 5.1 * e
	// omegaPAu is the plasma frequency used only as an ultraviolet cutoff
	// on the bare zero-point integral. The renormalized Casimir energy
	// does not depend on it.
	omegaPAu = 1.37e16

	// contactGap is the smallest wall-to-pillar gap kept in the rough-wall
	// average. Closer approaches are left out of the tunnel rate. They are
	// not a conductance.
	contactGap = 0.25e-9
)

// CasimirEnergyPerArea is the T=0 perfect-metal result, E/A = −π²ℏc/(720 a³).
func CasimirEnergyPerArea(a float64) float64 {
	return -math.Pi * math.Pi * hbar * c / (720 * a * a * a)
}

// CasimirPressure is −d(E/A)/da = −π²ℏc/(240 a⁴). Negative is attractive.
func CasimirPressure(a float64) float64 {
	return -math.Pi * math.Pi * hbar * c / (240 * a * a * a * a)
}

// CasimirEnergyDensity is (E/A)/a.
func CasimirEnergyDensity(a float64) float64 {
	return CasimirEnergyPerArea(a) / a
}

// casimirIntegral is the standard integral form
//
//	E/A = (ℏc / 2π²) ∫_0^∞ k² ln(1 − e^{−2ak}) dk
//
// evaluated by the series ∫ u² ln(1−e^{−u}) du = −2 ζ(4) = −π⁴/45.
// terms is the number of zeta terms kept; the rest is an Euler–Maclaurin tail.
func casimirIntegral(a float64, terms int) float64 {
	// ∫_0^∞ k² ln(1−e^{−2ak}) dk = 1/(8 a³) ∫_0^∞ u² ln(1−e^{−u}) du
	integralK := -2 * zeta4(terms) / (8 * a * a * a)
	return (hbar * c / (2 * math.Pi * math.Pi)) * integralK
}

// zeta4 is Σ m^{-4} from 1 to terms, plus the tail from terms+1.
func zeta4(terms int) float64 {
	var sum float64
	for m := 1; m <= terms; m++ {
		mf := float64(m)
		sum += 1 / (mf * mf * mf * mf)
	}
	m := float64(terms + 1)
	m2 := m * m
	m3 := m2 * m
	m4 := m2 * m2
	m5 := m4 * m
	m7 := m5 * m2
	// f = x^{-4}: ∫_m^∞ f + f/2 − f'/12 − f'''/720
	sum += 1/(3*m3) + 1/(2*m4) + 1/(3*m5) - 1/(6*m7)
	return sum
}

// kappa is the WKB decay constant of a rectangular barrier of height phi.
func kappa(phi float64) float64 {
	return math.Sqrt(2*mEle*phi) / hbar
}

// pillarRow is the number of pillars in one row of length L. The pillars
// run parallel to the plates. The top plate lies over the bottom plate, so
// the bottom plate is covered, and only the left side of each pillar is
// outside the plates. The row is a line, not a lattice filling the plate area.
func pillarRow(length, pitch float64) float64 {
	return length / pitch
}

// platePillarGap is the vacuum space on each side of a pillar of thickness
// side, centered between two plates separated by gap.
func platePillarGap(gap, side float64) float64 {
	return (gap - side) / 2
}

// pillarFace is the area of one pillar that faces one plate. The pillar
// runs under the plate, parallel to it, from the left connector across
// length. width is the pillar width along the row. The left end sticks
// out of the sandwich and is the connector, so it is not part of this face.
func pillarFace(length, width float64) float64 {
	return length * width
}

// vacuumField is one species in the quantum vacuum.
// Compton is ℏ/(mc). Zero means massless.
// Confined means the gold plates remove its modes from the gap.
// Couples means it sets the electron tunnel rates.
type vacuumField struct {
	name     string
	compton  float64
	confined bool
	couples  bool
}

// vacuumFields is the set whose zero-point motion could be asked to drive
// the junction. Only the photon both sees the gold and couples to the
// tunneling electron.
func vacuumFields() []vacuumField {
	const electron = 3.8615926796e-13 // ℏ/(m_e c)
	meV := 0.5109989e6
	return []vacuumField{
		{name: "photon", confined: true, couples: true},
		{name: "gluon"},
		{name: "graviton"},
		{name: "neutrino"},
		{name: "electron", compton: electron},
		{name: "muon", compton: electron / 206.768},
		{name: "W", compton: electron * meV / 80.379e9},
		{name: "Z", compton: electron * meV / 91.1876e9},
		{name: "Higgs", compton: electron * meV / 125.10e9},
		{name: "nucleon", compton: electron / 1836.15},
	}
}

// confinedWeight is this field's Casimir deficit in units of the
// electromagnetic result. Unconfined fields stand on both sides of the
// plates, so their weight is zero. A massive field that the plates did
// confine would be cut by exp(−2a mc/ℏ).
func confinedWeight(f vacuumField, a float64) float64 {
	if !f.confined {
		return 0
	}
	if f.compton == 0 {
		return 1
	}
	ex := -2 * a / f.compton
	if ex < -700 {
		return 0
	}
	return math.Exp(ex)
}

// tunnelAlphaEquilibrium is the plate-to-pillar rate ratio when every
// field is in equilibrium. The ratio is 1 for any field content.
func tunnelAlphaEquilibrium() float64 {
	return 1
}

// besselI0 is the modified Bessel function I_0.
func besselI0(x float64) float64 {
	if x < 0 {
		x = -x
	}
	if x > 40 {
		// I_0(x) ~ e^x / sqrt(2πx) (1 + 1/(8x) + 9/(128 x²))
		s := 1 + 1/(8*x) + 9/(128*x*x)
		return math.Exp(x) / math.Sqrt(2*math.Pi*x) * s
	}
	term := 1.0
	sum := 1.0
	y := x * x / 4
	for k := 1; k < 80; k++ {
		term *= y / float64(k*k)
		sum += term
		if term < sum*1e-17 {
			return sum
		}
	}
	return sum
}

// vibrateFactor is the time average ⟨exp(2 κ A cos θ)⟩ = I_0(2 κ A).
// A sinusoidal gap multiplies both tunnel directions by this factor,
// so their ratio does not change.
func vibrateFactor(kappa, amp float64) float64 {
	if amp <= 0 {
		return 1
	}
	return besselI0(2 * kappa * amp)
}

// casimirForce is the static force on one pillar displaced by x from the
// center, under the proximity approximation. Positive x is toward one
// plate. The force pulls the pillar toward the nearer plate.
func casimirForce(b0, x, face float64) float64 {
	k := math.Pi * math.Pi * hbar * c / 720
	return face * 3 * k * (math.Pow(b0-x, -4) - math.Pow(b0+x, -4))
}

// casimirCycleWork is the work done by that static force over one imposed
// oscillation x = A cos θ. The force is conservative, so the closed cycle
// does no work.
func casimirCycleWork(b0, amp, face float64) float64 {
	if amp <= 0 || amp >= b0 {
		return 0
	}
	const n = 1440
	dth := 2 * math.Pi / n
	var w float64
	for i := 0; i < n; i++ {
		th := dth * (float64(i) + 0.5)
		x := amp * math.Cos(th)
		dx := -amp * math.Sin(th) * dth
		w += casimirForce(b0, x, face) * dx
	}
	return w
}

// tunnelRate is the one-way attempt rate through a flat rectangular barrier.
// nu is the attempt frequency. A barrier of tens of nanometres underflows
// to zero, which is the physical result.
func tunnelRate(nu, kappa, barrier float64) float64 {
	exponent := -2 * kappa * barrier
	if exponent < -700 {
		return 0
	}
	return nu * math.Exp(exponent)
}

// roughTunnel averages the WKB rate over a Gaussian wall height of rms sigma.
// The mean plane stays at barrier, so high spots are thinner barriers and
// dominate the average. Heights that would leave a gap below contactGap are
// omitted. sigma <= 0 is the flat wall.
func roughTunnel(nu, kappa, barrier, sigma float64) float64 {
	if sigma <= 0 {
		return tunnelRate(nu, kappa, barrier)
	}
	hMax := barrier - contactGap
	if hMax <= 0 {
		return 0
	}
	// ∫_{h<hMax} ρ(h) exp(−2κ(b−h)) dh
	// = exp(−2κb + 2 κ²σ²) Φ((hMax − 2κσ²)/σ)
	z := (hMax - 2*kappa*sigma*sigma) / sigma
	logT := -2*kappa*barrier + 2*kappa*kappa*sigma*sigma + logNormCDF(z)
	// No open patch transmits better than a gap of contactGap.
	if maxLog := -2 * kappa * contactGap; logT > maxLog {
		logT = maxLog
	}
	if logT <= -700 {
		return 0
	}
	return nu * math.Exp(logT)
}

// logNormCDF is log Φ(z) for the standard normal. The tails use the
// Mills-ratio asymptotic so a 10σ asperity does not underflow to zero
// before the tunnel exponent is added.
func logNormCDF(z float64) float64 {
	if z > 8 {
		return 0
	}
	if z < -8 {
		az := -z
		logP := -0.5*z*z - 0.5*math.Log(2*math.Pi) - math.Log(az)
		// Next term of Φ ~ φ/|z| (1 − 1/z²).
		if az*az > 1 {
			logP += math.Log(1 - 1/(z*z))
		}
		return logP
	}
	p := 0.5 * math.Erfc(-z/math.Sqrt2)
	if p == 0 {
		return math.Inf(-1)
	}
	return math.Log(p)
}

// bareEnergyDensity integrates (ℏω/2) ω²/(π² c³) up to a plasma cutoff.
// This is the cutoff-dependent zero-point density, not an observable.
func bareEnergyDensity(omegaC float64) float64 {
	w4 := omegaC * omegaC * omegaC * omegaC
	return hbar * w4 / (8 * math.Pi * math.Pi * c * c * c)
}

// Radio frequencies, ITU: 3 kHz through 300 GHz.
const (
	radioHzLow  = 3e3
	radioHzHigh = 300e9
)

// radioZeroPoint is the electromagnetic zero-point energy density
// between two frequencies. It is the same on both sides of the plates.
func radioZeroPoint(f1, f2 float64) float64 {
	w := func(f float64) float64 { return 2 * math.Pi * f }
	return bareEnergyDensity(w(f2)) - bareEnergyDensity(w(f1))
}

// radioThermal is the Rayleigh–Jeans energy density in the same band.
// At room temperature ℏω ≪ kT across the radio band, so each mode holds kT.
func radioThermal(f1, f2, T float64) float64 {
	w1 := 2 * math.Pi * f1
	w2 := 2 * math.Pi * f2
	return kB * T * (w2*w2*w2 - w1*w1*w1) / (3 * math.Pi * math.Pi * c * c * c)
}

// casimirBandFraction is the share of the Casimir integral
//
//	∫ k² ln(1 − e^{−2ak}) dk
//
// that comes from wave numbers below 2πf/c. Radio wavelengths are
// millimetres to kilometres, so this share is negligible at a 100 nm gap.
func casimirBandFraction(a, f float64) float64 {
	kMax := 2 * math.Pi * f / c
	const n = 4000
	dk := kMax / n
	var sum float64
	for i := 1; i <= n; i++ {
		k := (float64(i) - 0.5) * dk
		sum += k * k * lnOneMinusExp(-2*a*k)
	}
	sum *= dk
	full := -math.Pi * math.Pi * math.Pi * math.Pi / (360 * a * a * a)
	return sum / full
}

// lnOneMinusExp is ln(1 − e^{x}) for x < 0.
func lnOneMinusExp(x float64) float64 {
	if x > -1e-8 {
		return math.Log(-x)
	}
	if x < -40 {
		return -math.Exp(x)
	}
	return math.Log(1 - math.Exp(x))
}

// spectralRatio is u_out/u_in under a hard plasma cutoff.
// The Casimir piece is the renormalized deficit, so the ratio is barely
// above 1 at a 100 nm gap. It is the atoll argument turned into a number,
// not a transport coefficient derived from QED.
func spectralRatio(a, omegaC float64) float64 {
	uOut := bareEnergyDensity(omegaC)
	uIn := uOut + CasimirEnergyDensity(a)
	if uIn <= 0 {
		return math.Inf(1)
	}
	return uOut / uIn
}

// Junction is one wall-to-pillar tunnel barrier.
//
// Gamma is the geometric mean of the two unbiased one-way electron rates.
// Alpha is Γ(wall→pillar) / Γ(pillar→wall) at V = 0.
// Alpha = 1 is detailed balance. Alpha ≠ 1 is the ratchet assumption.
type Junction struct {
	Gamma float64
	Alpha float64
	C     float64
}

// openCircuitVoltage is (kT/e) ln α, the bias at which the two rates match.
func (j Junction) openCircuitVoltage(T float64) float64 {
	if j.Alpha <= 0 {
		return math.NaN()
	}
	return (kB * T / e) * math.Log(j.Alpha)
}

// Current is the conventional current in the direction that charges the
// pillar negative (wall positive). Positive current increases v.
//
//	Γ_wp = Γ √α exp(−eV/2kT)
//	Γ_pw = Γ / √α exp(+eV/2kT)
//
// so Γ_wp/Γ_pw = α exp(−eV/kT). At α = 1 this is detailed balance.
func (j Junction) Current(v, T float64) float64 {
	if j.Gamma == 0 || j.Alpha <= 0 || T <= 0 {
		return 0
	}
	beta := e / (kB * T)
	voc := math.Log(j.Alpha) / beta
	x := 0.5 * beta * (voc - v)
	return 2 * e * j.Gamma * sinh(x)
}

// acCyclePower is the average of v I(v) over v = V cos θ.
// That product is the power the junction delivers. At detailed balance
// the current opposes v, so an imposed tone is absorbed.
func acCyclePower(j Junction, T, amp float64) float64 {
	if amp == 0 {
		return 0
	}
	const n = 720
	var sum float64
	for i := 0; i < n; i++ {
		th := 2 * math.Pi * (float64(i) + 0.5) / n
		v := amp * math.Cos(th)
		sum += v * j.Current(v, T)
	}
	return sum / n
}

// planckPowerDensity is the power per hertz one matched channel can
// exchange with a thermal bath, ℏω / (exp(ℏω/kT) − 1). The zero-point
// term ℏω/2 is not part of this available power.
func planckPowerDensity(f, T float64) float64 {
	x := 2 * math.Pi * hbar * f / (kB * T)
	if x < 1e-4 {
		return kB * T * (1 - x/2)
	}
	return 2 * math.Pi * hbar * f / (math.Exp(x) - 1)
}

// Conductance is |dI/dV| of the tunnel current at zero bias.
func (j Junction) Conductance(T float64) float64 {
	if j.Gamma == 0 || j.Alpha <= 0 || T <= 0 {
		return 0
	}
	beta := e / (kB * T)
	x := 0.5 * math.Log(j.Alpha) // slope of the tunnel current at v = 0
	return beta * e * j.Gamma * math.Cosh(clamp(x, 40))
}

func sinh(x float64) float64 {
	if x > 40 {
		return math.Sinh(40)
	}
	if x < -40 {
		return -math.Sinh(40)
	}
	return math.Sinh(x)
}
