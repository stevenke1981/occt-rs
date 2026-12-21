//! 2D and 3D axis-aligned bounding boxes (`Bnd_Box2d`, `Bnd_Box`).

use crate::{Point2, Point3, Vec2, Vec3};

/// Axis-aligned 2D bounding box (`Bnd_Box2d`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BBox2 {
    pub min: Point2,
    pub max: Point2,
}

impl BBox2 {
    #[must_use]
    pub fn from_point(p: Point2) -> Self {
        Self { min: p, max: p }
    }

    #[must_use]
    pub fn from_points(points: impl IntoIterator<Item = Point2>) -> Option<Self> {
        let mut iter = points.into_iter();
        let first = iter.next()?;
        let mut bbox = Self::from_point(first);
        for p in iter {
            bbox.expand_point(p);
        }
        Some(bbox)
    }

    pub fn expand_point(&mut self, p: Point2) {
        self.min.x = self.min.x.min(p.x);
        self.min.y = self.min.y.min(p.y);
        self.max.x = self.max.x.max(p.x);
        self.max.y = self.max.y.max(p.y);
    }

    pub fn expand_box(&mut self, other: Self) {
        self.expand_point(other.min);
        self.expand_point(other.max);
    }

    #[must_use]
    pub fn contains_point(&self, p: Point2, tol: f64) -> bool {
        p.x >= self.min.x - tol
            && p.x <= self.max.x + tol
            && p.y >= self.min.y - tol
            && p.y <= self.max.y + tol
    }

    #[must_use]
    pub fn overlaps(&self, other: &Self, tol: f64) -> bool {
        self.min.x <= other.max.x + tol
            && self.max.x + tol >= other.min.x
            && self.min.y <= other.max.y + tol
            && self.max.y + tol >= other.min.y
    }

    /// Visit each overlapping pair once as (lower input index, higher input index).
    /// Sweeps the lower-coverage axis without allocating a list of all hits. The
    /// callback order is unspecified. Invalid bounds or non-finite tolerance
    /// fall back to the same pairwise predicate as `overlaps`.
    pub fn for_each_overlap(boxes: &[Self], tol: f64, mut visit: impl FnMut(usize, usize)) {
        if boxes.len() < 32
            || !tol.is_finite()
            || boxes.iter().any(|b| {
                !b.min.is_finite() || !b.max.is_finite() || b.max.x < b.min.x || b.max.y < b.min.y
            })
        {
            for (i, b) in boxes.iter().enumerate() {
                for (j, other) in boxes.iter().enumerate().skip(i + 1) {
                    if b.overlaps(other, tol) {
                        visit(i, j);
                    }
                }
            }
            return;
        }
        let mut bounds = boxes[0];
        let mut widths = 0.;
        let mut heights = 0.;
        for b in boxes {
            bounds.expand_box(*b);
            widths += (b.max.x - b.min.x + tol).max(0.);
            heights += (b.max.y - b.min.y + tol).max(0.);
        }
        // Long parallel walls may all span the longer axis. Estimate how many
        // intervals a sweep crosses per unit length on each axis instead.
        let span = bounds.size();
        let x = match (widths * span.y).partial_cmp(&(heights * span.x)) {
            Some(std::cmp::Ordering::Less) => true,
            Some(std::cmp::Ordering::Greater) => false,
            _ => span.x >= span.y,
        };
        // Drawing exporters often emit regular cells in scanline order.
        // Keep a preordered axis when both dense sweeps have comparable
        // coverage. This avoids sorting all indices across the short rows.
        let dense = boxes.len() >= 256 && widths > span.x * 16. && heights > span.y * 16.;
        let x = if dense
            && widths * span.y <= 2. * heights * span.x
            && heights * span.x <= 2. * widths * span.y
        {
            let sorted = |axis: bool| {
                boxes.windows(2).all(|p| {
                    if axis {
                        p[0].min.x <= p[1].min.x
                    } else {
                        p[0].min.y <= p[1].min.y
                    }
                })
            };
            if !sorted(x) && sorted(!x) { !x } else { x }
        } else {
            x
        };
        let lo = |i: usize| if x { boxes[i].min.x } else { boxes[i].min.y };
        // Small plan batches fit in a bounded stack index. Preserve already
        // ordered input and avoid sorting equal keys when enumerating pairs.
        if boxes.len() <= 128 {
            let mut indices = [0usize; 128];
            let order = &mut indices[..boxes.len()];
            let mut ordered = true;
            let mut previous = f64::NEG_INFINITY;
            for (i, index) in order.iter_mut().enumerate() {
                *index = i;
                let key = lo(i);
                ordered &= key >= previous;
                previous = key;
            }
            if !ordered {
                order.sort_unstable_by(|&a, &b| lo(a).total_cmp(&lo(b)));
            }
            for (pos, &i) in order.iter().enumerate() {
                let b = &boxes[i];
                let limit = if x { b.max.x } else { b.max.y } + tol;
                for &j in &order[pos + 1..] {
                    if lo(j) > limit {
                        break;
                    }
                    let other = &boxes[j];
                    // The ordered primary axis already overlaps for a nonnegative
                    // tolerance. Shrinking intervals still need both predicates.
                    let overlap = if tol < 0. {
                        b.overlaps(other, tol)
                    } else if x {
                        b.min.y <= other.max.y + tol && b.max.y + tol >= other.min.y
                    } else {
                        b.min.x <= other.max.x + tol && b.max.x + tol >= other.min.x
                    };
                    if overlap {
                        visit(i.min(j), i.max(j));
                    }
                }
            }
            return;
        }
        let mut order: Vec<_> = (0..boxes.len()).collect();
        order.sort_unstable_by(|a, b| lo(*a).total_cmp(&lo(*b)).then(a.cmp(b)));
        // On dense drawings a whole row of short edges often shares one
        // sweep coordinate. Cull groups on the other axis before testing
        // individual pairs. Sparse strips still use the simple scan.
        let (total, extent) = if x {
            (widths, span.x)
        } else {
            (heights, span.y)
        };
        if boxes.len() >= 256 && total > extent * 16. {
            let secondary = |i: usize| if x { boxes[i].min.y } else { boxes[i].min.x };
            // A few labels or short end rows should not force all regular
            // courses through the block scan. Count rows first, otherwise
            // scattered clouds with many singletons would pay a quadratic cost.
            let mut rows = 0;
            let mut short = false;
            for row in order.chunk_by_mut(|&i, &j| lo(i) == lo(j)) {
                rows += 1;
                if row.len() >= 12 {
                    row.sort_unstable_by(|&i, &j| secondary(i).total_cmp(&secondary(j)));
                } else if row.len() > 1 {
                    short = true;
                }
            }
            if rows <= order.len() / 12 {
                if short {
                    for row in order.chunk_by_mut(|&i, &j| lo(i) == lo(j)) {
                        if (2..12).contains(&row.len()) {
                            row.sort_unstable_by(|&i, &j| secondary(i).total_cmp(&secondary(j)));
                        }
                    }
                }
                Self::scan_rows(boxes, tol, x, &order, &mut visit);
            } else {
                Self::scan_groups(boxes, tol, x, &order, &mut visit);
            }
            return;
        }
        for (k, &i) in order.iter().enumerate() {
            let b = &boxes[i];
            let limit = if x { b.max.x } else { b.max.y } + tol;
            for &j in &order[k + 1..] {
                if lo(j) > limit {
                    break;
                }
                if b.overlaps(&boxes[j], tol) {
                    visit(i.min(j), i.max(j));
                }
            }
        }
    }
    // For regularly repeated rows, walk both sorted secondary axes once.
    // Discard only the expired prefix: interval ends need not be sorted.
    fn scan_rows(
        boxes: &[Self],
        tol: f64,
        x: bool,
        order: &[usize],
        visit: &mut impl FnMut(usize, usize),
    ) {
        let lo = |i: usize| if x { boxes[i].min.x } else { boxes[i].min.y };
        let hi = |i: usize| if x { boxes[i].max.x } else { boxes[i].max.y };
        let start = |i: usize| if x { boxes[i].min.y } else { boxes[i].min.x };
        let end = |i: usize| if x { boxes[i].max.y } else { boxes[i].max.x };
        let rows: Vec<_> = order.chunk_by(|&i, &j| lo(i) == lo(j)).collect();
        for (r, &left) in rows.iter().enumerate() {
            let limit = left
                .iter()
                .map(|&i| hi(i))
                .fold(f64::NEG_INFINITY, f64::max)
                + tol;
            for (offset, &right) in rows[r..].iter().enumerate() {
                if lo(right[0]) > limit {
                    break;
                }
                let mut first = 0;
                for (k, &i) in left.iter().enumerate() {
                    if offset == 0 {
                        first = first.max(k + 1);
                    }
                    while first < right.len() && end(right[first]) + tol < start(i) {
                        first += 1;
                    }
                    for &j in &right[first..] {
                        if start(j) > end(i) + tol {
                            break;
                        }
                        if boxes[i].overlaps(&boxes[j], tol) {
                            visit(i.min(j), i.max(j));
                        }
                    }
                }
            }
        }
    }

    fn scan_groups(
        boxes: &[Self],
        tol: f64,
        x: bool,
        order: &[usize],
        visit: &mut impl FnMut(usize, usize),
    ) {
        const N: usize = 12;
        let groups: Vec<_> = order
            .chunks(N)
            .map(|group| {
                let mut bounds = boxes[group[0]];
                for &i in &group[1..] {
                    bounds.expand_box(boxes[i]);
                }
                bounds
            })
            .collect();
        for (k, &i) in order.iter().enumerate() {
            let b = &boxes[i];
            let limit = if x { b.max.x } else { b.max.y } + tol;
            for (g, bounds) in groups.iter().enumerate().skip((k + 1) / N) {
                if (if x { bounds.min.x } else { bounds.min.y }) > limit {
                    break;
                }
                if !b.overlaps(bounds, tol) {
                    continue;
                }
                for &j in &order[(k + 1).max(g * N)..order.len().min((g + 1) * N)] {
                    if b.overlaps(&boxes[j], tol) {
                        visit(i.min(j), i.max(j));
                    }
                }
            }
        }
    }
    #[must_use]
    pub fn size(&self) -> Vec2 {
        self.max - self.min
    }

    #[must_use]
    pub fn center(&self) -> Point2 {
        Point2::new(
            0.5 * (self.min.x + self.max.x),
            0.5 * (self.min.y + self.max.y),
        )
    }
}

/// Axis-aligned 3D bounding box (`Bnd_Box`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BBox3 {
    pub min: Point3,
    pub max: Point3,
}

impl BBox3 {
    #[must_use]
    pub fn from_point(p: Point3) -> Self {
        Self { min: p, max: p }
    }

    #[must_use]
    pub fn from_points(points: impl IntoIterator<Item = Point3>) -> Option<Self> {
        let mut iter = points.into_iter();
        let first = iter.next()?;
        let mut bbox = Self::from_point(first);
        for p in iter {
            bbox.expand_point(p);
        }
        Some(bbox)
    }

    pub fn expand_point(&mut self, p: Point3) {
        self.min.x = self.min.x.min(p.x);
        self.min.y = self.min.y.min(p.y);
        self.min.z = self.min.z.min(p.z);
        self.max.x = self.max.x.max(p.x);
        self.max.y = self.max.y.max(p.y);
        self.max.z = self.max.z.max(p.z);
    }

    pub fn expand_box(&mut self, other: Self) {
        self.expand_point(other.min);
        self.expand_point(other.max);
    }

    #[must_use]
    pub fn contains_point(&self, p: Point3, tol: f64) -> bool {
        p.x >= self.min.x - tol
            && p.x <= self.max.x + tol
            && p.y >= self.min.y - tol
            && p.y <= self.max.y + tol
            && p.z >= self.min.z - tol
            && p.z <= self.max.z + tol
    }

    #[must_use]
    pub fn overlaps(&self, other: &Self, tol: f64) -> bool {
        self.min.x <= other.max.x + tol
            && self.max.x + tol >= other.min.x
            && self.min.y <= other.max.y + tol
            && self.max.y + tol >= other.min.y
            && self.min.z <= other.max.z + tol
            && self.max.z + tol >= other.min.z
    }

    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.min.is_finite() && self.max.is_finite()
    }

    #[must_use]
    pub fn size(&self) -> Vec3 {
        self.max - self.min
    }

    #[must_use]
    pub fn center(&self) -> Point3 {
        self.min.midpoint(self.max)
    }
}
