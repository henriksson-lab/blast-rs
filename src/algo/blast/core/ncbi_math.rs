//! Port of `include/algo/blast/core/ncbi_math.h` and `src/algo/blast/core/ncbi_math.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_long, c_void};
use crate::algo::blast::core::ncbi_std::{ABS, MAX, MIN};
use ncbi_toolkit::c_compat::{HUGE_VAL, exp, log, pre_dec, sin};

// ===== include/algo/blast/core/ncbi_math.h =====

/// Number of derivatives of log(x) to carry in gamma-related
/// computations
pub const LOGDERIV_ORDER_MAX: i32 = 4;

/// Number of derivatives of polygamma(x) to carry in gamma-related
/// computations for non-integral values of x
pub const POLYGAMMA_ORDER_MAX: i32 = LOGDERIV_ORDER_MAX;

/// value of pi is only used in gamma-related computations
pub const NCBIMATH_PI: f64 = 3.1415926535897932384626433832795;

/// Natural log(2)
pub const NCBIMATH_LN2: f64 = 0.69314718055994530941723212145818;

/// Natural log(PI)
pub const NCBIMATH_LNPI: f64 = 1.1447298858494001741434273513531;

// ===== src/algo/blast/core/ncbi_math.c =====

/// Exponentional with base e
///  @param x input operand
///  @return exp(x) - 1
#[rustfmt::skip] // rustfmt never finishes on this nesting
pub unsafe extern "C-unwind" fn blast_expm1(x: f64) -> f64 {
    let absx: f64 = ABS(x);

    if absx > 0.33 {
        return exp(x) - 1.0;
    }

    if absx < 1.0e-16 {
        return x;
    }

    x * (1.0 + x *
        (1.0 / 2.0 + x *
        (1.0 / 6.0 + x *
        (1.0 / 24.0 + x *
        (1.0 / 120.0 + x *
        (1.0 / 720.0 + x *
        (1.0 / 5040.0 + x *
        (1.0 / 40320.0 + x *
        (1.0 / 362880.0 + x *
        (1.0 / 3628800.0 + x *
        (1.0 / 39916800.0 + x *
        (1.0 / 479001600.0 +
            x / 6227020800.0))))))))))))
}

pub const DBL_EPSILON: f64 = 2.2204460492503131e-16;

/// Natural logarithm with shifted input
///  @param x input operand (x > -1)
///  @return log(x+1)
pub unsafe extern "C-unwind" fn blast_log1p(x: f64) -> f64 {
    let mut i: i32;
    let mut sum: f64;
    let mut y: f64;

    if ABS(x) >= 0.2 {
        return log(x + 1.);
    }

    /* Limit the loop to 500 terms. */
    i = 0;
    sum = 0.;
    y = x;
    while i < 500 {
        i += 1;
        sum += y / i as f64;
        if ABS(y) < DBL_EPSILON {
            break;
        }
        y *= x;
        i += 1;
        sum -= y / i as f64;
        if y < DBL_EPSILON {
            break;
        }
        y *= x;
    }
    sum
}

/// evaluate a specified-order derivative of ln(f(x))
/// @param order The order of derivative to evaluate (0...LOGDERIV_ORDER_MAX).
///              Derivative order 0 just computes ln(f(x))
/// @param u A list of numerical values of f(x) and its derivatives, all at
///          the same point x, to be used within the computations
/// @return 'order'-th derivative of ln(f(x)) or HUGE_VAL if
///          order is out of range or u[0] is zero
pub unsafe extern "C-unwind" fn s_log_derivative(order: i32, u: *mut f64) -> f64 {
    let mut i: i32;
    let mut y: [f64; (LOGDERIV_ORDER_MAX + 1) as usize] = [0.0; (LOGDERIV_ORDER_MAX + 1) as usize];
    let mut value: f64;
    let tmp: f64;

    if order < 0 || order > LOGDERIV_ORDER_MAX {
        return HUGE_VAL;
    }

    if order > 0 && *u.add(0) == 0.0 {
        return HUGE_VAL;
    }
    i = 1;
    while i <= order {
        y[i as usize] = *u.offset(i as isize) / *u.add(0);
        i += 1;
    }

    match order {
        0 => {
            if *u.add(0) > 0.0 {
                value = log(*u.add(0));
            } else {
                return HUGE_VAL;
            }
        }
        1 => {
            value = y[1];
        }
        2 => {
            value = y[2] - y[1] * y[1];
        }
        3 => {
            value = y[3] - 3.0 * y[2] * y[1] + 2.0 * y[1] * y[1] * y[1];
        }
        4 => {
            value = y[4] - 4.0 * y[3] * y[1] - 3.0 * y[2] * y[2]
                + 12.0
                    * y[2]
                    * ({
                        tmp = y[1] * y[1];
                        tmp
                    });
            value -= 6.0 * tmp * tmp;
        }
        _ => {
            return HUGE_VAL;
        }
    }
    value
}

/// auxiliary values for computation of derivative of ln(gamma(x))
pub static _default_gamma_coef: [f64; 11] = [
         4.694580336184385e+04,
        -1.560605207784446e+05,
         2.065049568014106e+05,
        -1.388934775095388e+05,
         5.031796415085709e+04,
        -9.601592329182778e+03,
         8.785855930895250e+02,
        -3.155153906098611e+01,
         2.908143421162229e-01,
        -2.319827630494973e-04,
         1.251639670050933e-10
         ];

/// Compute a specified-order derivative of ln(gamma(x))
///  evaluated at some point x
///  @param x Value at which derivative will be evaluated
///  @param order Order of derivative (0...POLYGAMMA_ORDER_MAX)
///  @return 'order'-th derivative of ln(gamma(x)) at specified x.
///          Accuracy is to 10 digits for x >= 1
pub unsafe extern "C-unwind" fn s_general_ln_gamma(x: f64, order: i32) -> f64 {
    let mut i: i32;
    let xx: f64;
    let tx: f64;
    let mut y: [f64; (POLYGAMMA_ORDER_MAX + 1) as usize] = [0.0; (POLYGAMMA_ORDER_MAX + 1) as usize];
    let mut tmp: f64;
    let mut value: f64;
    let mut coef: *mut f64;
    let xgamma_dim: i32 = (size_of_val(&_default_gamma_coef) / size_of::<f64>()) as i32;

    xx = x - 1.0; /* normalize from gamma(x + 1) to xx! */
    tx = xx + xgamma_dim as f64;
    i = 0;
    while i <= order {
        tmp = tx;
        /* sum the least significant terms first */
        coef = _default_gamma_coef.as_ptr().add(xgamma_dim as usize).cast_mut();
        if i == 0 {
            value = *pre_dec!(coef) / tmp;
            while coef.cast_const() > _default_gamma_coef.as_ptr() {
                value += *pre_dec!(coef) / pre_dec!(tmp);
            }
        } else {
            value = *pre_dec!(coef) / blast_powi(tmp, i + 1);
            while coef.cast_const() > _default_gamma_coef.as_ptr() {
                value += *pre_dec!(coef) / blast_powi(pre_dec!(tmp), i + 1);
            }
            tmp = blast_factorial(i);
            value *= if i % 2 == 0 { tmp } else { -tmp };
        }
        y[i as usize] = value;
        i += 1;
    }
    y[0] += 1.0;
    value = s_log_derivative(order, y.as_mut_ptr());
    tmp = tx + 0.5;
    match order {
        0 => {
            value += (NCBIMATH_LNPI + NCBIMATH_LN2) / 2.0 + (xx + 0.5) * log(tmp) - tmp;
        }
        1 => {
            value += log(tmp) - xgamma_dim as f64 / tmp;
        }
        2 => {
            value += (tmp + xgamma_dim as f64) / (tmp * tmp);
        }
        3 => {
            value -= (1.0 + 2.0 * xgamma_dim as f64 / tmp) / (tmp * tmp);
        }
        4 => {
            value += 2.0 * (1.0 + 3.0 * xgamma_dim as f64 / tmp) / (tmp * tmp * tmp);
        }
        _ => {
            tmp = blast_factorial(order - 2)
                * blast_powi(tmp, 1 - order)
                * (1.0 + ((order - 1) * xgamma_dim) as f64 / tmp);
            if order % 2 == 0 {
                value += tmp;
            } else {
                value -= tmp;
            }
        }
    }
    value
}

/// Compute, to 10-digit accuracy, a specified order
///  derivative of ln(abs(gamma(x))).
///  @param x value at which derivative will be evaluated
///  @param order Order of derivative (0...POLYGAMMA_ORDER_MAX)
///              order = 0, 1, 2, corresponds to ln(gamma),
///              digamma, trigamma, etc. Note that the value here
///              is one less than that suggested by the "di" and "tri"
///              prefixes of digamma, trigamma, etc. In other words,
///              it is truly the order of the derivative.
///   @return Computed derivative value, or HUGE_VAL if order is out of range
pub unsafe extern "C-unwind" fn s_poly_gamma(mut x: f64, order: i32) -> f64 {
    let mut value: f64;
    let mut tmp: f64;
    let mut y = [0f64; POLYGAMMA_ORDER_MAX as usize + 1];
    let mut sx: f64;

    if order < 0 || order > POLYGAMMA_ORDER_MAX {
        return HUGE_VAL;
    }

    if x >= 1. {
        return s_general_ln_gamma(x, order);
    }

    if x < 0. {
        value = s_general_ln_gamma(1. - x, order);
        value = if (order - 1) % 2 == 0 { value } else { -value };
        if order == 0 {
            sx = sin(NCBIMATH_PI * x);
            sx = ABS(sx);
            if (x < -0.1 && (x.ceil() == x || sx < 2. * DBL_EPSILON)) || sx == 0. {
                return HUGE_VAL;
            }
            value += NCBIMATH_LNPI - log(sx);
        } else {
            x *= NCBIMATH_PI;
            y[0] = sin(x);
            tmp = 1.;
            for k in 1..=order as usize {
                tmp *= NCBIMATH_PI;
                x += NCBIMATH_PI / 2.;
                y[k] = tmp * sin(x);
            }
            value -= s_log_derivative(order, y.as_mut_ptr());
        }
    } else {
        value = s_general_ln_gamma(1. + x, order);
        if order == 0 {
            if x == 0. {
                return HUGE_VAL;
            }
            value -= log(x);
        } else {
            tmp = blast_factorial(order - 1) * blast_powi(x, -order);
            value += if order % 2 == 0 { tmp } else { -tmp };
        }
    }
    value
}

/// Compute ln(abs(gamma(x))) to 10-digit accuracy
///  @param x Point to evaluate ln(abs(gamma(x)))
///  @return The function value
pub unsafe extern "C-unwind" fn s_ln_gamma(x: f64) -> f64 {
    s_poly_gamma(x, 0)
}

/// Tabulated values of the first few factorials
pub static kPrecomputedFactorial: [f64; 35] = [
       1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0, 3628800.0,
       39916800.0, 479001600.0, 6227020800.0, 87178291200.0, 1307674368000.0,
       20922789888000.0, 355687428096000.0, 6402373705728000.0, 
       121645100408832000.0, 2432902008176640000.0, 51090942171709440000.0, 
       1124000727777607680000.0, 25852016738884976640000.0, 
       620448401733239439360000.0, 15511210043330985984000000.0,
       403291461126605635584000000.0, 10888869450418352160768000000.0, 
       304888344611713860501504000000.0, 8841761993739701954543616000000.0, 
       265252859812191058636308480000000.0, 8222838654177922817725562880000000.0,
       263130836933693530167218012160000000.0, 
       8683317618811886495518194401280000000.0, 
       295232799039604140847618609643520000000.0
       ];

/// Factorial function
///  @param n input operand
///  @return (double)(1 * 2 * 3 * ... * n)
pub unsafe extern "C-unwind" fn blast_factorial(n: i32) -> f64 {
    if n < 0 {
        return 0.0; /* Undefined! */
    }

    if (n as usize) < kPrecomputedFactorial.len() {
        return kPrecomputedFactorial[n as usize];
    }

    exp(s_ln_gamma(n.wrapping_add(1) as f64))
}

/// log(gamma(n)), integral n
///  @param n input operand
///  @return log(1 * 2 * 3 * ... (n-1))
pub unsafe extern "C-unwind" fn blast_ln_gamma_int(n: i32) -> f64 {
    if (n > 1) && ((n as usize) < kPrecomputedFactorial.len()) {
        return log(kPrecomputedFactorial[n as usize - 1]);
    }

    s_ln_gamma(n as f64)
}

/// Maximum number of diagonals in the Romberg array
pub const MAX_DIAGS: i32 = 20;

/// Romberg numerical integrator
///  @param f Pointer to the function to integrate; the first argument
///               is the variable to integrate over, the second is a pointer
///               to a list of additional arguments that f may need
///  @param fargs Pointer to an array of extra arguments or parameters
///               needed to compute the function to be integrated. None
///               of the items in this list may vary over the region
///               of integration
///  @param p Left-hand endpoint of the integration interval
///  @param q Right-hand endpoint of the integration interval
///           (q is assumed > p)
///  @param eps The relative error tolerance that indicates convergence
///  @param epsit The number of consecutive diagonal entries in the
///               Romberg array whose relative difference must be less than
///               eps before convergence is assumed. This is presently
///               limited to 1, 2, or 3
///  @param itmin The minimum number of diagnonal Romberg entries that
///               will be computed
///  @return The computed integral of f() between p and q
pub unsafe extern "C-unwind" fn blast_romberg_integrate(
    f: Option<unsafe extern "C-unwind" fn(f64, *mut c_void) -> f64>,
    fargs: *mut c_void,
    p: f64,
    q: f64,
    eps: f64,
    mut epsit: i32,
    mut itmin: i32,
) -> f64 {
    let mut romb: [f64; MAX_DIAGS as usize] = [0.0; MAX_DIAGS as usize]; /* present list of Romberg values */
    let mut h: f64; /* mesh-size */
    let mut i: i32;
    let mut j: i32;
    let mut k: i32;
    let mut npts: i32;
    let mut n: c_long; /* 4^(error order in romb[i]) */
    let mut epsit_cnt: i32 = 0;
    let epsck: i32;
    let mut y: f64;
    let mut x: f64;
    let mut sum: f64;

    /* itmin = min. no. of iterations to perform */
    itmin = MAX(1, itmin);
    itmin = MIN(itmin, MAX_DIAGS - 1);

    /* epsit = min. no. of consecutive iterations that must satisfy epsilon */
    epsit = MAX(epsit, 1);
    /* default = 1 */
    epsit = MIN(epsit, 3);
    /* if > 3, the problem needs more prior analysis */
    epsck = itmin - epsit;

    npts = 1;
    h = q - p;
    x = (f.unwrap_unchecked())(p, fargs);
    if ABS(x) == HUGE_VAL {
        return x;
    }
    y = (f.unwrap_unchecked())(q, fargs);
    if ABS(y) == HUGE_VAL {
        return y;
    }
    romb[0] = 0.5 * h * (x + y); /* trapezoidal rule */
    i = 1;
    while i < MAX_DIAGS {
        /* sum of ordinates for
        x = p+0.5*h, p+1.5*h, ..., q-0.5*h */
        sum = 0.0;
        k = 0;
        x = p + 0.5 * h;
        while k < npts {
            y = (f.unwrap_unchecked())(x, fargs);
            if ABS(y) == HUGE_VAL {
                return y;
            }
            sum += y;
            k += 1;
            x += h;
        }
        romb[i as usize] = 0.5 * (romb[(i - 1) as usize] + h * sum); /* new trapezoidal estimate */

        /* Update Romberg array with new column */
        n = 4;
        j = i - 1;
        while j >= 0 {
            romb[j as usize] = (n as f64 * romb[(j + 1) as usize] - romb[j as usize]) / (n - 1) as f64;
            n *= 4;
            j -= 1;
        }

        if i > epsck {
            if ABS(romb[1] - romb[0]) > eps * ABS(romb[0]) {
                epsit_cnt = 0;
                i += 1;
                npts *= 2;
                h *= 0.5;
                continue;
            }
            epsit_cnt += 1;
            if i >= itmin && epsit_cnt >= epsit {
                return romb[0];
            }
        }
        i += 1;
        npts *= 2;
        h *= 0.5;
    }
    HUGE_VAL
}

/// Greatest common divisor
///  @param a First operand (any integer)
///  @param b Second operand (any integer)
///  @return The largest integer that evenly divides a and b
pub unsafe extern "C-unwind" fn blast_gcd(mut a: i32, mut b: i32) -> i32 {
    let mut c: i32;

    b = ABS(b);
    if b > a {
        c = a;
        a = b;
        b = c;
    }

    while b != 0 {
        c = a % b;
        a = b;
        b = c;
    }
    a
}

/// Divide 3 numbers by their greatest common divisor
/// @param a First integer [in] [out]
/// @param b Second integer [in] [out]
/// @param c Third integer [in] [out]
/// @return The greatest common divisor
pub unsafe extern "C-unwind" fn blast_gdb3(a: *mut i32, b: *mut i32, c: *mut i32) -> i32 {
    let g: i32;
    if *b == 0 {
        g = blast_gcd(*a, *c);
    } else {
        g = blast_gcd(*a, blast_gcd(*b, *c));
    }
    if g > 1 {
        *a /= g;
        *b /= g;
        *c /= g;
    }
    g
}

/// Nearest integer
///  @param x Input to round (rounded value must be representable
///           as a 32-bit signed integer)
///  @return floor(x + 0.5);
pub unsafe extern "C-unwind" fn blast_nint(mut x: f64) -> c_long {
    x += if x >= 0. { 0.5 } else { -0.5 };
    x as c_long
}

/// Integral power of x
/// @param x floating-point base of the exponential
/// @param n (integer) exponent
/// @return x multiplied by itself n times
pub unsafe extern "C-unwind" fn blast_powi(mut x: f64, mut n: i32) -> f64 {
    let mut y: f64;

    if n == 0 {
        return 1.;
    }

    if x == 0. {
        if n < 0 {
            return HUGE_VAL;
        }
        return 0.;
    }

    if n < 0 {
        x = 1. / x;
        n = -n;
    }

    y = 1.;
    while n > 0 {
        if n & 1 != 0 {
            y *= x;
        }
        n /= 2;
        x *= x;
    }
    y
}

/// Logarithm of the factorial
///  @param x input operand
///  @return log(1 * 2 * 3 * ... * x)
pub unsafe extern "C-unwind" fn blast_ln_factorial(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    } else {
        return s_ln_gamma(x + 1.0);
    }
}

pub const HAVE_ERF: i32 = 1;

pub const NCBI_INCLUDE_NCBI_ERF_C: i32 = 1;
