//! Reusable numerical solvers (`math_BrentMinimum`, `math_BissecNewton`, linear `Gauss`):
//! bracketed root finding, golden-section minimization, and dense `n×n` Gaussian elimination.

/// Finds a root of `f` inside `[a, b]` where `f(a)` and `f(b)` have opposite signs
/// (or nearly zero at an endpoint) using Brent's hybrid secant/IQ/bisection method.
pub fn brent_root<F: Fn(f64) -> f64>(
    f: F,
    mut a: f64,
    mut b: f64,
    tol: f64,
    max_iter: usize,
) -> Option<f64> {
    let mut fa = f(a);
    let mut fb = f(b);
    if !fa.is_finite() || !fb.is_finite() {
        return None;
    }
    if fa.abs() <= tol {
        return Some(a);
    }
    if fb.abs() <= tol {
        return Some(b);
    }
    if (fa > 0.0) == (fb > 0.0) {
        return None;
    }
    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb);
    }
    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut mflag = true;
    let eps = tol.max(1e-14);

    for _ in 0..max_iter {
        if fb.abs() <= eps || (b - a).abs() <= eps {
            return Some(b);
        }
        let mut s = if (fa - fc).abs() > 1e-15 && (fb - fc).abs() > 1e-15 {
            // Inverse quadratic interpolation.
            a * fb * fc / ((fa - fb) * (fa - fc))
                + b * fa * fc / ((fb - fa) * (fb - fc))
                + c * fa * fb / ((fc - fa) * (fc - fb))
        } else {
            // Secant step.
            b - fb * (b - a) / (fb - fa)
        };
        let cond1 = {
            let lo = (3.0 * a + b) * 0.25;
            let (mn, mx) = if lo < b { (lo, b) } else { (b, lo) };
            !(mn..=mx).contains(&s)
        };
        let cond2 = mflag && (s - b).abs() >= (b - c).abs() * 0.5;
        let cond3 = !mflag && (s - b).abs() >= (c - d).abs() * 0.5;
        let cond4 = mflag && (b - c).abs() < eps;
        let cond5 = !mflag && (c - d).abs() < eps;
        if cond1 || cond2 || cond3 || cond4 || cond5 || !s.is_finite() {
            s = 0.5 * (a + b);
            mflag = true;
        } else {
            mflag = false;
        }
        let fs = f(s);
        if !fs.is_finite() {
            return None;
        }
        d = c;
        c = b;
        fc = fb;
        if (fa > 0.0) != (fs > 0.0) {
            b = s;
            fb = fs;
        } else {
            a = s;
            fa = fs;
        }
        if fa.abs() < fb.abs() {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut fa, &mut fb);
        }
    }
    Some(b)
}

/// Minimizes a unimodal scalar function `f` on `[a, b]` via golden-section search.
pub fn golden_section_min<F: Fn(f64) -> f64>(
    f: F,
    mut a: f64,
    mut b: f64,
    tol: f64,
    max_iter: usize,
) -> (f64, f64) {
    let inv_phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = b - inv_phi * (b - a);
    let mut d = a + inv_phi * (b - a);
    let mut fc = f(c);
    let mut fd = f(d);
    let eps = tol.max(1e-12);
    for _ in 0..max_iter {
        if (b - a).abs() <= eps {
            break;
        }
        if fc <= fd {
            b = d;
            d = c;
            fd = fc;
            c = b - inv_phi * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + inv_phi * (b - a);
            fd = f(d);
        }
    }
    let x = 0.5 * (a + b);
    (x, f(x))
}

/// Solves a dense `n × n` linear system `A x = b` via Gaussian elimination with partial pivoting.
/// Returns `None` if `A` is singular or dimensions do not match.
#[must_use]
pub fn solve_linear_nxn(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if n == 0 || a.len() != n || a.iter().any(|row| row.len() != n) {
        return None;
    }
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut rhs: Vec<f64> = b.to_vec();
    for k in 0..n {
        let mut piv = k;
        let mut max_val = m[k][k].abs();
        for (i, row) in m.iter().enumerate().skip(k + 1) {
            if row[k].abs() > max_val {
                max_val = row[k].abs();
                piv = i;
            }
        }
        if !max_val.is_finite() || max_val <= 1e-14 {
            return None;
        }
        m.swap(k, piv);
        rhs.swap(k, piv);
        let pivot = m[k][k];
        let pivot_row = m[k][k..].to_vec();
        for i in (k + 1)..n {
            let factor = m[i][k] / pivot;
            for (dst, &src) in m[i][k..].iter_mut().zip(&pivot_row) {
                *dst -= factor * src;
            }
            rhs[i] -= factor * rhs[k];
        }
    }
    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut sum = rhs[i];
        for (j, &xj) in x.iter().enumerate().skip(i + 1) {
            sum -= m[i][j] * xj;
        }
        x[i] = sum / m[i][i];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn brent_golden_and_linear_solver() {
        let r = brent_root(|x| x * x - 2.0, 0.0, 2.0, 1e-12, 100).expect("sqrt2");
        assert!((r - std::f64::consts::SQRT_2).abs() < 1e-11);
        assert!(brent_root(|x| x * x + 1.0, -1.0, 1.0, 1e-12, 50).is_none());

        let (xm, ym) = golden_section_min(|x| (x - 1.3).powi(2) + 2.0, -5.0, 5.0, 1e-9, 100);
        assert!((xm - 1.3).abs() < 1e-7);
        assert!((ym - 2.0).abs() < 1e-10);

        let a = vec![vec![2.0, 1.0], vec![1.0, 3.0]];
        let b = vec![5.0, 10.0];
        let x = solve_linear_nxn(&a, &b).expect("solve");
        assert!((x[0] - 1.0).abs() < 1e-12 && (x[1] - 3.0).abs() < 1e-12);
        assert!(solve_linear_nxn(&[vec![1.0, 2.0], vec![2.0, 4.0]], &[1.0, 2.0]).is_none());
    }
}
