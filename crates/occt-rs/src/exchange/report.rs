//! Validity, exact volume and area, bounding box and topology counts.

use std::collections::HashSet;

use occt_core::KernelResult;
use occt_io::StepValidation;
use occt_math::{BBox3, Tolerance};
use occt_topo::{BRepStore, free_boundaries, validate_solid, validate_solid_geometry};

use crate::analysis::{Problem, Shape, check_shape};

use super::bbox::body_bbox;
use super::facemesh::{body_faces, body_shells};
use super::measure::measure;
use super::{Body, ShapeSet};

#[derive(Debug, Clone, Default)]
pub struct BodyReport {
    pub solid: bool,
    pub name: String,
    pub valid: bool,
    /// Every edge is used twice with opposite directions.
    pub closed: bool,
    pub issues: Vec<String>,
    /// Geometric faults found by [`deep_report`].
    pub problems: Vec<Problem>,
    /// Signed by face orientation; absent for open shells.
    pub volume: Option<f64>,
    pub area: Option<f64>,
    pub bbox: Option<BBox3>,
    pub shells: usize,
    pub faces: usize,
    pub wires: usize,
    pub edges: usize,
    pub vertices: usize,
    /// Values the source file declares, beside those of the loaded geometry.
    pub validation: Vec<PropertyCheck>,
}

/// A declared validation property and its exact counterpart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PropertyCheck {
    /// `"volume"`, `"area"` or `"centroid"`; the centroid compares distance.
    pub quantity: &'static str,
    pub declared: f64,
    pub computed: f64,
    pub relative_error: f64,
}

#[derive(Debug, Clone, Default)]
pub struct Report {
    pub bodies: Vec<BodyReport>,
    pub solids: usize,
    pub shells: usize,
    pub faces: usize,
    pub edges: usize,
    pub vertices: usize,
    /// Sum over the solids.
    pub volume: f64,
    pub area: f64,
    pub bbox: Option<BBox3>,
    pub valid: bool,
}

fn counts(store: &BRepStore, body: Body, out: &mut BodyReport) -> KernelResult<()> {
    let mut edges = HashSet::new();
    let mut vertices = HashSet::new();
    for face in body_faces(store, body)? {
        let face = store.face(face.id)?;
        out.faces += 1;
        for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
            out.wires += 1;
            for oriented in &store.wire(wire)?.edges {
                if edges.insert(oriented.id) {
                    let edge = store.edge(oriented.id)?;
                    vertices.insert(edge.start);
                    vertices.insert(edge.end);
                }
            }
        }
    }
    out.edges = edges.len();
    out.vertices = vertices.len();
    out.shells = body_shells(store, body)?.len();
    Ok(())
}

fn examine(store: &mut BRepStore, body: Body, out: &mut BodyReport) -> KernelResult<()> {
    counts(store, body, out)?;
    match body {
        Body::Solid(id) => {
            let topology = validate_solid(store, id)?;
            out.closed = topology.is_closed_manifold;
            if !out.closed {
                out.issues.push(format!(
                    "not a closed manifold: {} open and {} non-manifold edges",
                    topology.open_edges, topology.non_manifold_edges
                ));
            }
            if let Err(error) = validate_solid_geometry(store, id, Tolerance::STANDARD) {
                out.issues.push(error.to_string());
            }
            match measure(store, id) {
                Ok(p) => {
                    out.area = Some(p.area);
                    out.volume = Some(p.volume);
                    if p.volume <= 0.0 {
                        out.issues.push("the volume is not positive".to_owned());
                    }
                }
                Err(error) => out.issues.push(error.to_string()),
            }
        }
        Body::Shell(id) => {
            out.closed = free_boundaries(store, id)?.is_empty();
            match occt_io::shell_properties(store, id) {
                Ok(p) => out.area = Some(p.area),
                Err(error) => out.issues.push(error.to_string()),
            }
        }
    }
    match body_bbox(store, body) {
        Ok(bbox) => out.bbox = Some(bbox),
        Err(error) => out.issues.push(error.to_string()),
    }
    Ok(())
}

/// Compares the declared properties of a part with what was measured.
fn declared(store: &BRepStore, body: Body, values: StepValidation, out: &mut BodyReport) {
    let mut add = |quantity, declared: f64, computed: f64, scale: f64| {
        out.validation.push(PropertyCheck {
            quantity,
            declared,
            computed,
            relative_error: (computed - declared).abs() / scale.abs().max(1e-12),
        });
    };
    if let (Some(a), Some(b)) = (values.volume, out.volume) {
        add("volume", a, b, a);
    }
    if let (Some(a), Some(b)) = (values.area, out.area) {
        add("area", a, b, a);
    }
    if let (Some(centre), Body::Solid(id)) = (values.centroid, body) {
        if let (Ok(found), Some(volume)) = (occt_io::solid_centroid(store, id), out.volume) {
            add("centroid", 0.0, found.distance(centre), volume.abs().cbrt());
        }
    }
}

/// Geometric checks: crossing wires and faces, entities off their surfaces,
/// shell orientation and cavity placement.
fn examine_geometry(store: &BRepStore, body: Body, out: &mut BodyReport) {
    let shape = match body {
        Body::Solid(id) => Shape::Solid(id),
        Body::Shell(id) => Shape::Shell(id),
    };
    match check_shape(store, shape) {
        Ok(found) => {
            out.issues.extend(found.problems.iter().map(|p| {
                format!(
                    "{:?}: faces {:?}, edges {:?}, vertices {:?}",
                    p.kind, p.faces, p.edges, p.vertices
                )
            }));
            out.issues
                .extend(found.unchecked.iter().map(|u| format!("not checked: {u}")));
            out.problems = found.problems;
        }
        Err(error) => out.issues.push(format!("not checked: {error}")),
    }
}

/// Examines every part. Problems are recorded per body, not returned as errors.
pub fn report(set: &mut ShapeSet) -> KernelResult<Report> {
    examine_parts(set, false)
}

/// [`report`] with the geometric checks of [`crate::analysis::check_shape`].
/// A test that could not run also leaves a body invalid.
pub fn deep_report(set: &mut ShapeSet) -> KernelResult<Report> {
    examine_parts(set, true)
}

fn examine_parts(set: &mut ShapeSet, deep: bool) -> KernelResult<Report> {
    let mut out = Report {
        valid: true,
        ..Report::default()
    };
    for index in 0..set.parts.len() {
        let body = set.parts[index].body;
        let mut one = BodyReport {
            solid: matches!(body, Body::Solid(_)),
            name: set.parts[index].name.clone(),
            ..BodyReport::default()
        };
        examine(&mut set.store, body, &mut one)?;
        if let Some(values) = set.details.get(&index).and_then(|d| d.validation) {
            declared(&set.store, body, values, &mut one);
        }
        if deep {
            examine_geometry(&set.store, body, &mut one);
        }
        one.valid = one.issues.is_empty();
        out.valid &= one.valid;
        if one.solid {
            out.solids += 1;
            out.volume += one.volume.unwrap_or(0.0);
        }
        out.shells += one.shells;
        out.faces += one.faces;
        out.edges += one.edges;
        out.vertices += one.vertices;
        out.area += one.area.unwrap_or(0.0);
        if let Some(b) = one.bbox {
            match &mut out.bbox {
                Some(total) => {
                    total.expand_point(b.min);
                    total.expand_point(b.max);
                }
                None => out.bbox = Some(b),
            }
        }
        out.bodies.push(one);
    }
    Ok(out)
}
