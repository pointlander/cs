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
