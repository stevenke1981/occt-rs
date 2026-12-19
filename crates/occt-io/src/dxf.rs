//! Pure-Rust AutoCAD DXF R12 writer for exporting 2D section contours (`LINE` / closed `POLYLINE`).

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult};
use occt_math::Point3;

/// Writes closed/open 3D section contour polylines as an AutoCAD DXF R12 ASCII document.
pub fn write_dxf_contours(contours: &[Vec<Point3>], closed: bool) -> KernelResult<String> {
    if contours.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "write_dxf_contours",
            detail: "contours must be non-empty".to_owned(),
        });
    }
    let mut out = String::with_capacity(1024);
    out.push_str("0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n0\nENDSEC\n");
    out.push_str("0\nSECTION\n2\nENTITIES\n");
    let flag = i32::from(closed);
    for contour in contours {
        if contour.len() < 2 {
            continue;
        }
        let _ = write!(&mut out, "0\nPOLYLINE\n8\n0\n66\n1\n70\n{flag}\n");
        for p in contour {
            if !p.is_finite() {
                return Err(KernelError::IoFormatError {
                    format: "DXF",
                    detail: "contour contains non-finite coordinate".to_owned(),
                });
            }
            let _ = write!(
                &mut out,
                "0\nVERTEX\n8\n0\n10\n{:.6}\n20\n{:.6}\n30\n{:.6}\n",
                p.x, p.y, p.z
            );
        }
        out.push_str("0\nSEQEND\n");
    }
    out.push_str("0\nENDSEC\n0\nEOF\n");
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dxf_writes_valid_ac1009_polyline() {
        let loop_pts = vec![
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(4.0, 0.0, 1.0),
            Point3::new(4.0, 2.0, 1.0),
            Point3::new(0.0, 2.0, 1.0),
        ];
        let dxf = write_dxf_contours(&[loop_pts], true).expect("dxf");
        assert!(dxf.contains("AC1009"));
        assert!(dxf.contains("POLYLINE"));
        assert_eq!(dxf.matches("0\nVERTEX\n").count(), 4);
        assert!(dxf.contains("SEQEND"));
        assert!(dxf.trim_end().ends_with("EOF"));
    }
}
