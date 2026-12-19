//! Mechanical primitive builders composed from exact analytic `MakeRevol` and RMF `MakePipe`:
//! `MakeHollowCylinder` (thick-walled pipe/tube) and `MakeHelixSweep` (helical coil spring).

use std::f64::consts::TAU;

use occt_core::{KernelError, KernelResult};
use occt_math::{Ax3, Point3};
use occt_topo::{BRepStore, SolidId};

use crate::{MakePipe, MakeRevol};

/// Exact analytic thick-walled hollow cylinder / tube (`Plane` annular caps + inner/outer `Cylinder`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeHollowCylinder {
    pub frame: Ax3,
    pub outer_radius: f64,
    pub inner_radius: f64,
    pub height: f64,
}

impl MakeHollowCylinder {
    #[must_use]
    pub const fn new(frame: Ax3, outer_radius: f64, inner_radius: f64, height: f64) -> Self {
        Self {
            frame,
            outer_radius,
            inner_radius,
            height,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if !self.outer_radius.is_finite()
            || !self.inner_radius.is_finite()
            || !self.height.is_finite()
            || self.inner_radius <= 0.0
            || self.outer_radius <= self.inner_radius
            || self.height <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeHollowCylinder::build",
                detail: "require 0 < inner_radius < outer_radius and height > 0".to_owned(),
            });
        }
        let profile = [
            [self.inner_radius, 0.0],
            [self.outer_radius, 0.0],
            [self.outer_radius, self.height],
            [self.inner_radius, self.height],
        ];
        MakeRevol::new(self.frame, &profile).build(store)
    }
}

/// Helical coil spring / screw sweep built via parallel-transport RMF [`MakePipe`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeHelixSweep {
    pub coil_radius: f64,
    pub wire_radius: f64,
    pub pitch: f64,
    pub turns: f64,
    pub profile_segments: usize,
    pub segments_per_turn: usize,
}

impl MakeHelixSweep {
    #[must_use]
    pub const fn new(coil_radius: f64, wire_radius: f64, pitch: f64, turns: f64) -> Self {
        Self {
            coil_radius,
            wire_radius,
            pitch,
            turns,
            profile_segments: 8,
            segments_per_turn: 12,
        }
    }

    #[must_use]
    pub const fn with_resolution(
        mut self,
        profile_segments: usize,
        segments_per_turn: usize,
    ) -> Self {
        self.profile_segments = profile_segments;
        self.segments_per_turn = segments_per_turn;
        self
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if !self.coil_radius.is_finite()
            || !self.wire_radius.is_finite()
            || !self.pitch.is_finite()
            || !self.turns.is_finite()
            || self.wire_radius <= 0.0
            || self.coil_radius <= self.wire_radius
            || self.pitch <= 0.0
            || self.turns <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeHelixSweep::build",
                detail: "require coil_radius > wire_radius > 0, pitch > 0, turns > 0".to_owned(),
            });
        }
        let prof_n = self.profile_segments.max(4);
        let segs = ((self.turns * self.segments_per_turn.max(6) as f64).ceil() as usize).max(4);
        let profile: Vec<[f64; 2]> = (0..prof_n)
            .map(|i| {
                let a = TAU * i as f64 / prof_n as f64;
                let (s, c) = a.sin_cos();
                [self.wire_radius * c, self.wire_radius * s]
            })
            .collect();
        let total_angle = TAU * self.turns;
        let spine: Vec<Point3> = (0..=segs)
            .map(|i| {
                let t = i as f64 / segs as f64;
                let a = total_angle * t;
                let (s, c) = a.sin_cos();
                Point3::new(
                    self.coil_radius * c,
                    self.coil_radius * s,
                    self.pitch * self.turns * t,
                )
            })
            .collect();
        MakePipe::new(&profile, &spine).build(store)
    }
}
