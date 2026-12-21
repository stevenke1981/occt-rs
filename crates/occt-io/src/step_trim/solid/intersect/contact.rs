use super::{BBox2, EdgeId, FaceDomain, HCurve, UvMargin, UvSeg, curve_bbox2};

const CONTACT_DEPTH: u8 = 12;
const PARAM_MARGIN: f64 = 64.0 * f64::EPSILON;

#[derive(Debug)]
pub(super) struct EdgeContact {
    edge: EdgeId,
    ranges: Vec<[f64; 2]>,
}

fn contact_ranges(seg: &UvSeg, uv: &BBox2, margin: UvMargin) -> Vec<[f64; 2]> {
    let mut ranges = Vec::new();
    if seg.micro_boxes.iter().any(|mb| margin.overlaps(mb, uv)) {
        collect_ranges(
            &seg.hcurve,
            seg.bbox,
            seg.edge_params,
            uv,
            margin,
            0,
            &mut ranges,
        );
    }
    ranges
}

fn collect_ranges(
    curve: &HCurve,
    bbox: BBox2,
    params: [f64; 2],
    uv: &BBox2,
    margin: UvMargin,
    depth: u8,
    out: &mut Vec<[f64; 2]>,
) {
    if !margin.overlaps(&bbox, uv) {
        return;
    }
    if depth >= CONTACT_DEPTH || (margin.contains(uv, bbox.min) && margin.contains(uv, bbox.max)) {
        out.push([params[0].min(params[1]), params[0].max(params[1])]);
        return;
    }
    let [p, q] = params;
    let middle = p.midpoint(q);
    let (left, right) = curve.split_half();
    collect_ranges(
        &left,
        curve_bbox2(&left).unwrap_or(bbox),
        [p, middle],
        uv,
        margin,
        depth + 1,
        out,
    );
    collect_ranges(
        &right,
        curve_bbox2(&right).unwrap_or(bbox),
        [middle, q],
        uv,
        margin,
        depth + 1,
        out,
    );
}

/// Keep distinct crossings of the same seam as separate parameter intervals.
/// Either UV curve may be reversed or use a different knot partition.
pub(super) fn edge_contacts(domain: &FaceDomain, uv: &BBox2) -> Vec<EdgeContact> {
    let margin = domain.margin(uv);
    domain
        .segs
        .iter()
        .filter(|seg| margin.overlaps(&seg.bbox, uv))
        .filter_map(|seg| {
            let ranges = contact_ranges(seg, uv, margin);
            (!ranges.is_empty()).then_some(EdgeContact {
                edge: seg.edge,
                ranges,
            })
        })
        .collect()
}

pub(super) fn same_edge_contact(a: &[EdgeContact], b: &[EdgeContact]) -> bool {
    a.iter().any(|sa| {
        b.iter().filter(|sb| sb.edge == sa.edge).any(|sb| {
            sb.ranges.iter().any(|&[lo, hi]| {
                sa.ranges
                    .iter()
                    .any(|&[a_lo, a_hi]| lo <= a_hi + PARAM_MARGIN && a_lo <= hi + PARAM_MARGIN)
            })
        })
    })
}
