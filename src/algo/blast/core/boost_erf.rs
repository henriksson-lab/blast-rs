//! Port of `src/algo/blast/core/boost_erf.c` and `src/algo/blast/core/boost_erf.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::Boolean;
use crate::c_compat::{exp, fmuladd};

// ===== src/algo/blast/core/boost_erf.c =====

pub const FALSE: Boolean = 0;

pub const TRUE: Boolean = 1;

pub unsafe extern "C" fn erf_impl(z: f64, mut invert: i32) -> f64 {
    if z < 0.0 {
        if invert == 0 {
            return -erf_impl(-z, invert);
        } else if z < -0.5 {
            return 2.0 - erf_impl(-z, invert);
        } else {
            return 1.0 + erf_impl(-z, FALSE as i32);
        }
    }

    let mut result: f64;

    /* Big bunch of selection statements now to pick
    which implementation to use,
    try to put most likely options first: */
    if z < 0.5 {
        /* We're going to calculate erf: */
        if z < 1e-10 {
            if z == 0.0 {
                result = 0.0;
            } else {
                static c: f64 = 0.003379167095512573896158903121545171688;
                result = fmuladd(z, 1.125, z * c);
            }
        } else {
            /* Maximum Deviation Found:                     1.561e-17
            Expected Error Term:                         1.561e-17
            Maximum Relative Change in Control Points:   1.155e-04
            Max Error found at double precision =        2.961182e-17 */
            static y: f64 = 1.044948577880859375;
            static p: [f64; 5] = [
                0.0834305892146531832907,
                -0.338165134459360935041,
                -0.0509990735146777432841,
                -0.00772758345802133288487,
                -0.000322780120964605683831,
            ];

            static q: [f64; 5] = [
                1.0,
                0.455004033050794024546,
                0.0875222600142252549554,
                0.00858571925074406212772,
                0.000370900071787748000569,
            ];

            let zz: f64 = z * z;

            let p_: f64 = fmuladd(fmuladd(fmuladd(fmuladd(p[4], zz, p[3]), zz, p[2]), zz, p[1]), zz, p[0]);
            let q_: f64 = fmuladd(fmuladd(fmuladd(fmuladd(q[4], zz, q[3]), zz, q[2]), zz, q[1]), zz, q[0]);

            result = z * (y + p_ / q_);
        }
    } else if (if invert != 0 { (z < 28.0) as i32 } else { (z < 5.8) as i32 }) != 0 {
        /* We'll be calculating erfc: */
        invert = (invert == 0) as i32;

        if z < 1.5 {
            /* Maximum Deviation Found:                     3.702e-17
            Expected Error Term:                         3.702e-17
            Maximum Relative Change in Control Points:   2.845e-04
            Max Error found at double precision =        4.841816e-17 */
            static y: f64 = 0.405935764312744140625;
            static p: [f64; 6] = [
                -0.098090592216281240205,
                0.178114665841120341155,
                0.191003695796775433986,
                0.0888900368967884466578,
                0.0195049001251218801359,
                0.00180424538297014223957,
            ];

            static q: [f64; 7] = [
                1.0,
                1.84759070983002217845,
                1.42628004845511324508,
                0.578052804889902404909,
                0.12385097467900864233,
                0.0113385233577001411017,
                0.337511472483094676155e-5,
            ];

            let x: f64 = z - 0.5;
            let p_: f64 = fmuladd(
                fmuladd(fmuladd(fmuladd(fmuladd(p[5], x, p[4]), x, p[3]), x, p[2]), x, p[1]),
                x,
                p[0],
            );
            let q_: f64 = fmuladd(
                fmuladd(fmuladd(fmuladd(fmuladd(q[5], x, q[4]), x, q[3]), x, q[2]), x, q[1]),
                x,
                q[0],
            );

            result = y + p_ / q_;
            result *= exp(-z * z) / z;
        } else if z < 2.5 {
            /* Max Error found at double precision =        6.599585e-18
            Maximum Deviation Found:                     3.909e-18
            Expected Error Term:                         3.909e-18
            Maximum Relative Change in Control Points:   9.886e-05 */
            static y: f64 = 0.50672817230224609375;
            static p: [f64; 6] = [
                -0.0243500476207698441272,
                0.0386540375035707201728,
                0.04394818964209516296,
                0.0175679436311802092299,
                0.00323962406290842133584,
                0.000235839115596880717416,
            ];

            static q: [f64; 6] = [
                1.0,
                1.53991494948552447182,
                0.982403709157920235114,
                0.325732924782444448493,
                0.0563921837420478160373,
                0.00410369723978904575884,
            ];

            let x: f64 = z - 1.5;
            let p_: f64 = fmuladd(
                fmuladd(fmuladd(fmuladd(fmuladd(p[5], x, p[4]), x, p[3]), x, p[2]), x, p[1]),
                x,
                p[0],
            );
            let q_: f64 = fmuladd(
                fmuladd(fmuladd(fmuladd(fmuladd(q[5], x, q[4]), x, q[3]), x, q[2]), x, q[1]),
                x,
                q[0],
            );

            result = y + p_ / q_;
            result *= exp(-z * z) / z;
        } else if z < 4.5 {
            /* Maximum Deviation Found:                     1.512e-17
            Expected Error Term:                         1.512e-17
            Maximum Relative Change in Control Points:   2.222e-04
            Max Error found at double precision =        2.062515e-17 */
            static y: f64 = 0.5405750274658203125;
            static p: [f64; 6] = [
                0.00295276716530971662634,
                0.0137384425896355332126,
                0.00840807615555585383007,
                0.00212825620914618649141,
                0.000250269961544794627958,
                0.113212406648847561139e-4,
            ];

            static q: [f64; 6] = [
                1.0,
                1.04217814166938418171,
                0.442597659481563127003,
                0.0958492726301061423444,
                0.0105982906484876531489,
                0.000479411269521714493907,
            ];

            let x: f64 = z - 3.5;
            let p_: f64 = fmuladd(
                fmuladd(fmuladd(fmuladd(fmuladd(p[5], x, p[4]), x, p[3]), x, p[2]), x, p[1]),
                x,
                p[0],
            );
            let q_: f64 = fmuladd(
                fmuladd(fmuladd(fmuladd(fmuladd(q[5], x, q[4]), x, q[3]), x, q[2]), x, q[1]),
                x,
                q[0],
            );

            result = y + p_ / q_;
            result *= exp(-z * z) / z;
        } else {
            /* Max Error found at double precision =        2.997958e-17
            Maximum Deviation Found:                     2.860e-17
            Expected Error Term:                         2.859e-17
            Maximum Relative Change in Control Points:   1.357e-05 */
            static y: f64 = 0.5579090118408203125;
            static p: [f64; 7] = [
                0.00628057170626964891937,
                0.0175389834052493308818,
                -0.212652252872804219852,
                -0.687717681153649930619,
                -2.5518551727311523996,
                -3.22729451764143718517,
                -2.8175401114513378771,
            ];

            static q: [f64; 7] = [
                1.0,
                2.79257750980575282228,
                11.0567237927800161565,
                15.930646027911794143,
                22.9367376522880577224,
                13.5064170191802889145,
                5.48409182238641741584,
            ];

            let x: f64 = 1.0 / z;
            let p_: f64 = fmuladd(
                fmuladd(
                    fmuladd(fmuladd(fmuladd(fmuladd(p[6], x, p[5]), x, p[4]), x, p[3]), x, p[2]),
                    x,
                    p[1],
                ),
                x,
                p[0],
            );
            let q_: f64 = fmuladd(
                fmuladd(
                    fmuladd(fmuladd(fmuladd(fmuladd(q[6], x, q[5]), x, q[4]), x, q[3]), x, q[2]),
                    x,
                    q[1],
                ),
                x,
                q[0],
            );

            result = y + p_ / q_;
            result *= exp(-z * z) / z;
        }
    } else {
        /* Any value of z larger than 28 will underflow to zero: */
        result = 0.0;
        invert = (invert == 0) as i32;
    }

    if invert != 0 {
        result = 1.0 - result;
    }

    result
}

/// Error function
pub unsafe extern "C" fn erf(z: f64) -> f64 {
    erf_impl(z, FALSE as i32)
}

/// Complementary error function
pub unsafe extern "C" fn erf_c(z: f64) -> f64 {
    erf_impl(z, TRUE as i32)
}
