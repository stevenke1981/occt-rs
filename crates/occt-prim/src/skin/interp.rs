//! B-spline interpolation with value and derivative conditions.

use occt_core::{KernelResult, eval_basis_ders, find_knot_span};

use super::bezier::Pole;
use super::invalid;

/// The `order`-th derivative of the spline at `t` must equal `target`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Condition {
    pub t: f64,
    pub order: usize,
    pub target: Pole,
}

impl Condition {
    pub fn value(t: f64, target: Pole) -> Self {
        Self {
            t,
            order: 0,
            target,
        }
    }
}

pub(super) fn bezier_knots(degree: usize) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(std::iter::repeat_n(1.0, degree + 1));
    knots
}

/// Solves for the poles. Conditions must be sorted by `t`, one per pole; the
/// collocation matrix is then banded.
pub(super) fn solve(
    degree: usize,
    knots: &[f64],
    conditions: &[Condition],
) -> KernelResult<Vec<Pole>> {
    let n = knots.len() - degree - 1;
    if conditions.len() != n {
        return Err(invalid("spline interpolation is not square"));
    }
    // Row storage: first column and `degree + 1` values.
    let mut rows: Vec<(usize, Vec<f64>, Pole)> = conditions
        .iter()
        .map(|c| {
            let span = find_knot_span(n, degree, c.t, knots);
            let ders = eval_basis_ders(span, c.t, degree, c.order, knots);
            (span - degree, ders[c.order][..=degree].to_vec(), c.target)
        })
        .collect();
    let band = 2 * degree + 2;
    let mut matrix: Vec<Vec<f64>> = Vec::with_capacity(n);
    let mut rhs = Vec::with_capacity(n);
    for (first, values, target) in rows.drain(..) {
        let mut row = vec![0.0; n];
        row[first..first + values.len()].copy_from_slice(&values);
        matrix.push(row);
        rhs.push(target);
    }
    for col in 0..n {
        let last = (col + band).min(n);
        let pivot = (col..last)
            .max_by(|&a, &b| matrix[a][col].abs().total_cmp(&matrix[b][col].abs()))
            .unwrap_or(col);
        if matrix[pivot][col].abs() <= 1e-300 {
            return Err(invalid("singular spline interpolation"));
        }
        matrix.swap(col, pivot);
        rhs.swap(col, pivot);
        let end = (col + 2 * band).min(n);
        for row in col + 1..last {
            let factor = matrix[row][col] / matrix[col][col];
            if factor == 0.0 {
                continue;
            }
            let (above, below) = matrix.split_at_mut(row);
            for (value, pivot) in below[0][col..end].iter_mut().zip(&above[col][col..end]) {
                *value -= factor * pivot;
            }
            let pivot = rhs[col];
            for (value, pivot) in rhs[row].iter_mut().zip(pivot) {
                *value -= factor * pivot;
            }
        }
    }
    let mut out = vec![[0.0; 4]; n];
    for row in (0..n).rev() {
        let end = (row + 2 * band).min(n);
        for k in 0..4 {
            let tail: f64 = (row + 1..end).map(|c| matrix[row][c] * out[c][k]).sum();
            out[row][k] = (rhs[row][k] - tail) / matrix[row][row];
        }
    }
    Ok(out)
}

/// Derivative at `nodes[at]` of the polynomial through all the points.
pub(super) fn lagrange_derivative(nodes: &[f64], values: &[Pole], at: usize) -> Pole {
    let x = nodes[at];
    let mut out = [0.0; 4];
    for (i, value) in values.iter().enumerate() {
        let mut slope = 0.0;
        for j in (0..nodes.len()).filter(|&j| j != i) {
            let mut term = 1.0 / (nodes[i] - nodes[j]);
            for k in (0..nodes.len()).filter(|&k| k != i && k != j) {
                term *= (x - nodes[k]) / (nodes[i] - nodes[k]);
            }
            slope += term;
        }
        for k in 0..4 {
            out[k] += value[k] * slope;
        }
    }
    out
}
