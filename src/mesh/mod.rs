//! Meshes: constructive solid geometry, meshing of every solid, and mesh
//! file input/output (STL, OBJ, PLY, legacy VTK).

pub mod csg;
pub mod solids;
pub mod triangulate;

pub use csg::{Csg, Plane, Polygon};
pub use solids::{MeshOptions, Mesher};

use crate::error::{Error, Result};
use crate::math::{v3, Affine, Vec3};
use std::collections::HashMap;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

/// Indexed triangle mesh.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
}

impl Mesh {
    /// Triangulate (fan) the polygons of a CSG object and weld vertices.
    pub fn from_csg(c: &Csg) -> Mesh {
        let mut m = Mesh::default();
        let mut map: HashMap<(i64, i64, i64), usize> = HashMap::new();
        let q = 1e9;
        let mut idx = |m: &mut Mesh, v: Vec3| -> usize {
            let key = ((v.x * q).round() as i64, (v.y * q).round() as i64, (v.z * q).round() as i64);
            *map.entry(key).or_insert_with(|| {
                m.vertices.push(v);
                m.vertices.len() - 1
            })
        };
        for p in &c.polygons {
            let ids: Vec<usize> = p.vertices.iter().map(|v| idx(&mut m, *v)).collect();
            for k in 1..ids.len() - 1 {
                let t = [ids[0], ids[k], ids[k + 1]];
                if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
                    m.triangles.push(t);
                }
            }
        }
        m
    }

    pub fn to_csg(&self) -> Csg {
        Csg::from_loops(self.triangles.iter().map(|t| t.iter().map(|&i| self.vertices[i]).collect()).collect())
    }

    pub fn volume(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| self.vertices[t[0]].dot(self.vertices[t[1]].cross(self.vertices[t[2]])))
            .sum::<f64>()
            / 6.0
    }

    pub fn area(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| {
                let (a, b, c) = (self.vertices[t[0]], self.vertices[t[1]], self.vertices[t[2]]);
                0.5 * (b - a).cross(c - a).length()
            })
            .sum()
    }

    pub fn bounding_box(&self) -> Option<(Vec3, Vec3)> {
        let f = *self.vertices.first()?;
        Some(self.vertices.iter().fold((f, f), |(lo, hi), v| (lo.min(*v), hi.max(*v))))
    }

    pub fn transformed(&self, t: &Affine) -> Mesh {
        let mut m = Mesh { vertices: self.vertices.iter().map(|v| t.apply(*v)).collect(), triangles: self.triangles.clone() };
        if t.is_reflection() {
            m.triangles.iter_mut().for_each(|t| t.swap(1, 2));
        }
        m
    }

    /// Append another mesh.
    pub fn append(&mut self, o: &Mesh) {
        let off = self.vertices.len();
        self.vertices.extend_from_slice(&o.vertices);
        self.triangles.extend(o.triangles.iter().map(|t| [t[0] + off, t[1] + off, t[2] + off]));
    }

    /// Check that every edge is shared by exactly two triangles with
    /// opposite orientation (closed, consistently oriented surface).
    pub fn is_closed(&self) -> bool {
        let mut edges: HashMap<(usize, usize), i32> = HashMap::new();
        for t in &self.triangles {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *edges.entry((a, b)).or_insert(0) += 1;
            }
        }
        edges.iter().all(|(&(a, b), &n)| n == 1 && edges.get(&(b, a)) == Some(&1))
    }

    /// Point-in-solid test by ray parity (the mesh must be closed).
    pub fn contains(&self, p: Vec3) -> bool {
        // an irrational-ish direction avoids hitting edges exactly
        let d = Vec3::new(0.5773502691896258, 0.6123724356957945, 0.5400617248673217);
        let mut hits = 0;
        for t in &self.triangles {
            let (a, b, c) = (self.vertices[t[0]], self.vertices[t[1]], self.vertices[t[2]]);
            // Moeller-Trumbore
            let e1 = b - a;
            let e2 = c - a;
            let h = d.cross(e2);
            let det = e1.dot(h);
            if det.abs() < 1e-15 {
                continue;
            }
            let f = 1.0 / det;
            let s = p - a;
            let u = f * s.dot(h);
            if !(0.0..=1.0).contains(&u) {
                continue;
            }
            let q = s.cross(e1);
            let v = f * d.dot(q);
            if v < 0.0 || u + v > 1.0 {
                continue;
            }
            if f * e2.dot(q) > 0.0 {
                hits += 1;
            }
        }
        hits % 2 == 1
    }

    fn normal(&self, t: &[usize; 3]) -> Vec3 {
        let (a, b, c) = (self.vertices[t[0]], self.vertices[t[1]], self.vertices[t[2]]);
        (b - a).cross(c - a).normalized()
    }

    // --------------------------------------------------------------- output

    pub fn write_stl_ascii<W: Write>(&self, w: &mut W, name: &str) -> Result<()> {
        writeln!(w, "solid {name}")?;
        for t in &self.triangles {
            let n = self.normal(t);
            writeln!(w, "  facet normal {:e} {:e} {:e}", n.x, n.y, n.z)?;
            writeln!(w, "    outer loop")?;
            for &i in t {
                let v = self.vertices[i];
                writeln!(w, "      vertex {:e} {:e} {:e}", v.x, v.y, v.z)?;
            }
            writeln!(w, "    endloop")?;
            writeln!(w, "  endfacet")?;
        }
        writeln!(w, "endsolid {name}")?;
        Ok(())
    }

    pub fn write_stl_binary<W: Write>(&self, w: &mut W) -> Result<()> {
        let mut header = [0u8; 80];
        let h = b"rsg4ometry binary STL";
        header[..h.len()].copy_from_slice(h);
        w.write_all(&header)?;
        w.write_all(&(self.triangles.len() as u32).to_le_bytes())?;
        for t in &self.triangles {
            let n = self.normal(t);
            for v in std::iter::once(n).chain(t.iter().map(|&i| self.vertices[i])) {
                for c in [v.x, v.y, v.z] {
                    w.write_all(&(c as f32).to_le_bytes())?;
                }
            }
            w.write_all(&[0, 0])?;
        }
        Ok(())
    }

    /// Write an STL file (binary if the extension is `.stlb` or `binary`).
    pub fn write_stl_file(&self, path: impl AsRef<Path>, binary: bool) -> Result<()> {
        let mut w = BufWriter::new(std::fs::File::create(path)?);
        if binary {
            self.write_stl_binary(&mut w)
        } else {
            self.write_stl_ascii(&mut w, "rsg4ometry")
        }
    }

    /// Read an ASCII or binary STL file.
    pub fn read_stl_file(path: impl AsRef<Path>) -> Result<Mesh> {
        let mut data = Vec::new();
        std::fs::File::open(path)?.read_to_end(&mut data)?;
        Mesh::read_stl(&data)
    }

    /// Parse STL data (ASCII or binary), welding identical vertices.
    pub fn read_stl(data: &[u8]) -> Result<Mesh> {
        let mut tris: Vec<[Vec3; 3]> = Vec::new();
        let is_binary = data.len() >= 84 && {
            let n = u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as usize;
            data.len() == 84 + n * 50
        };
        if is_binary {
            let n = u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as usize;
            let f = |o: usize| f32::from_le_bytes([data[o], data[o + 1], data[o + 2], data[o + 3]]) as f64;
            for i in 0..n {
                let b = 84 + i * 50 + 12;
                let p = |k: usize| v3(f(b + k * 12), f(b + k * 12 + 4), f(b + k * 12 + 8));
                tris.push([p(0), p(1), p(2)]);
            }
        } else {
            let text = String::from_utf8_lossy(data);
            let mut cur = Vec::new();
            for line in text.lines() {
                let mut it = line.split_whitespace();
                if it.next() == Some("vertex") {
                    let c: Vec<f64> = it.map(|s| s.parse::<f64>()).collect::<std::result::Result<_, _>>().map_err(|e| {
                        Error::Invalid(format!("bad STL vertex `{line}`: {e}"))
                    })?;
                    if c.len() != 3 {
                        return Err(Error::Invalid(format!("bad STL vertex `{line}`")));
                    }
                    cur.push(v3(c[0], c[1], c[2]));
                    if cur.len() == 3 {
                        tris.push([cur[0], cur[1], cur[2]]);
                        cur.clear();
                    }
                }
            }
        }
        let mut m = Mesh::default();
        let mut map: HashMap<(u64, u64, u64), usize> = HashMap::new();
        for t in tris {
            let mut ids = [0; 3];
            for (k, v) in t.iter().enumerate() {
                let key = (v.x.to_bits(), v.y.to_bits(), v.z.to_bits());
                ids[k] = *map.entry(key).or_insert_with(|| {
                    m.vertices.push(*v);
                    m.vertices.len() - 1
                });
            }
            if ids[0] != ids[1] && ids[1] != ids[2] && ids[0] != ids[2] {
                m.triangles.push(ids);
            }
        }
        Ok(m)
    }
}

/// A mesh with a name and material, e.g. one placed volume of a scene.
#[derive(Clone, Debug)]
pub struct LabelledMesh {
    pub name: String,
    pub material: String,
    pub mesh: Mesh,
}

/// Write several meshes as a Wavefront OBJ file, one object each.
pub fn write_obj<W: Write>(w: &mut W, meshes: &[LabelledMesh]) -> Result<()> {
    writeln!(w, "# rsg4ometry")?;
    let mut off = 1;
    for m in meshes {
        writeln!(w, "o {}", m.name.replace(char::is_whitespace, "_"))?;
        writeln!(w, "usemtl {}", m.material.replace(char::is_whitespace, "_"))?;
        for v in &m.mesh.vertices {
            writeln!(w, "v {} {} {}", v.x, v.y, v.z)?;
        }
        for t in &m.mesh.triangles {
            writeln!(w, "f {} {} {}", t[0] + off, t[1] + off, t[2] + off)?;
        }
        off += m.mesh.vertices.len();
    }
    Ok(())
}

/// Write several meshes as one ASCII PLY file.
pub fn write_ply<W: Write>(w: &mut W, meshes: &[LabelledMesh]) -> Result<()> {
    let nv: usize = meshes.iter().map(|m| m.mesh.vertices.len()).sum();
    let nf: usize = meshes.iter().map(|m| m.mesh.triangles.len()).sum();
    writeln!(w, "ply\nformat ascii 1.0\ncomment rsg4ometry")?;
    writeln!(w, "element vertex {nv}\nproperty double x\nproperty double y\nproperty double z")?;
    writeln!(w, "element face {nf}\nproperty list uchar int vertex_indices\nproperty int volume_id\nend_header")?;
    for m in meshes {
        for v in &m.mesh.vertices {
            writeln!(w, "{} {} {}", v.x, v.y, v.z)?;
        }
    }
    let mut off = 0;
    for (id, m) in meshes.iter().enumerate() {
        for t in &m.mesh.triangles {
            writeln!(w, "3 {} {} {} {}", t[0] + off, t[1] + off, t[2] + off, id)?;
        }
        off += m.mesh.vertices.len();
    }
    Ok(())
}

/// Write several meshes as a legacy VTK polydata file with per-cell
/// `volume_id` and `material_id` data (viewable in ParaView), the
/// replacement for pyg4ometry's VTK viewer.
pub fn write_vtk<W: Write>(w: &mut W, meshes: &[LabelledMesh]) -> Result<()> {
    let nv: usize = meshes.iter().map(|m| m.mesh.vertices.len()).sum();
    let nf: usize = meshes.iter().map(|m| m.mesh.triangles.len()).sum();
    writeln!(w, "# vtk DataFile Version 3.0\nrsg4ometry\nASCII\nDATASET POLYDATA")?;
    writeln!(w, "POINTS {nv} double")?;
    for m in meshes {
        for v in &m.mesh.vertices {
            writeln!(w, "{} {} {}", v.x, v.y, v.z)?;
        }
    }
    writeln!(w, "POLYGONS {nf} {}", nf * 4)?;
    let mut off = 0;
    for m in meshes {
        for t in &m.mesh.triangles {
            writeln!(w, "3 {} {} {}", t[0] + off, t[1] + off, t[2] + off)?;
        }
        off += m.mesh.vertices.len();
    }
    let mut mats: Vec<&str> = Vec::new();
    writeln!(w, "CELL_DATA {nf}\nSCALARS volume_id int 1\nLOOKUP_TABLE default")?;
    for (id, m) in meshes.iter().enumerate() {
        for _ in &m.mesh.triangles {
            writeln!(w, "{id}")?;
        }
    }
    writeln!(w, "SCALARS material_id int 1\nLOOKUP_TABLE default")?;
    for m in meshes {
        let id = match mats.iter().position(|x| *x == m.material) {
            Some(i) => i,
            None => {
                mats.push(&m.material);
                mats.len() - 1
            }
        };
        for _ in &m.mesh.triangles {
            writeln!(w, "{id}")?;
        }
    }
    Ok(())
}

/// Write labelled meshes to a file; the format is chosen from the
/// extension (`.stl`, `.obj`, `.ply`, `.vtk`).
pub fn write_meshes(path: impl AsRef<Path>, meshes: &[LabelledMesh]) -> Result<()> {
    let path = path.as_ref();
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    let mut w = BufWriter::new(std::fs::File::create(path)?);
    match ext.as_str() {
        "stl" => {
            let mut all = Mesh::default();
            for m in meshes {
                all.append(&m.mesh);
            }
            all.write_stl_ascii(&mut w, "rsg4ometry")
        }
        "obj" => write_obj(&mut w, meshes),
        "ply" => write_ply(&mut w, meshes),
        "vtk" => write_vtk(&mut w, meshes),
        _ => Err(Error::Unsupported(format!("mesh format `.{ext}`"))),
    }
}
