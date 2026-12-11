//! Readers for FLUKA binary output (pyg4ometry `analysis.flukaData`):
//! `USRBIN` and `USRBDX` estimator files and `MGDRAW` / `USERDUMP`
//! collision tapes. The files are sequences of Fortran unformatted
//! records (little-endian 4-byte length, data, length).

use crate::error::{Error, Result};
use std::path::Path;

fn err(msg: impl Into<String>) -> Error {
    Error::Invalid(format!("FLUKA data: {}", msg.into()))
}

/// The Fortran records of a file, with their byte offsets.
#[derive(Clone, Debug, Default)]
pub struct FortranFile {
    pub records: Vec<(usize, Vec<u8>)>,
}

impl FortranFile {
    pub fn read(path: impl AsRef<Path>) -> Result<FortranFile> {
        FortranFile::parse(&std::fs::read(path)?)
    }

    pub fn parse(bytes: &[u8]) -> Result<FortranFile> {
        let mut records = vec![];
        let mut pos = 0;
        while pos < bytes.len() {
            if pos + 4 > bytes.len() {
                return Err(err(format!("truncated record marker at byte {pos}")));
            }
            let n = i32::from_le_bytes(bytes[pos..pos + 4].try_into().unwrap());
            if n < 0 || pos + 8 + n as usize > bytes.len() {
                return Err(err(format!("bad record length {n} at byte {pos}")));
            }
            let n = n as usize;
            let end = &bytes[pos + 4 + n..pos + 8 + n];
            if end != &bytes[pos..pos + 4] {
                return Err(err(format!("record at byte {pos}: mismatched length markers")));
            }
            records.push((pos, bytes[pos + 4..pos + 4 + n].to_vec()));
            pos += 8 + n;
        }
        Ok(FortranFile { records })
    }

    /// Record lengths (pyg4ometry `debugDumpFile` prints these).
    pub fn record_sizes(&self) -> Vec<usize> {
        self.records.iter().map(|r| r.1.len()).collect()
    }
}

/// Little-endian field reader.
struct Fields<'a> {
    d: &'a [u8],
    p: usize,
}

impl<'a> Fields<'a> {
    fn new(d: &'a [u8]) -> Self {
        Fields { d, p: 0 }
    }
    fn i(&mut self) -> i32 {
        let v = i32::from_le_bytes(self.d[self.p..self.p + 4].try_into().unwrap());
        self.p += 4;
        v
    }
    fn f(&mut self) -> f32 {
        let v = f32::from_le_bytes(self.d[self.p..self.p + 4].try_into().unwrap());
        self.p += 4;
        v
    }
    fn s(&mut self, n: usize) -> String {
        let v = String::from_utf8_lossy(&self.d[self.p..self.p + n]).trim_matches(|c: char| c == ' ' || c == '\0').to_string();
        self.p += n;
        v
    }
}

fn floats(d: &[u8]) -> Vec<f32> {
    d.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect()
}

/// Run header common to the estimator files.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RunHeader {
    pub title: String,
    pub time: String,
    pub weight: f32,
    pub ncase: i32,
    pub nbatch: i32,
}

impl RunHeader {
    fn parse(d: &[u8]) -> Result<RunHeader> {
        if !matches!(d.len(), 116 | 120 | 124 | 128) {
            return Err(err(format!("unexpected run header length {}", d.len())));
        }
        let mut f = Fields::new(d);
        let mut h = RunHeader { title: f.s(80), time: f.s(32), weight: f.f(), ncase: 1, nbatch: 1 };
        match d.len() {
            120 => h.ncase = f.i(),
            124 => {
                h.ncase = f.i();
                h.nbatch = f.i();
            }
            128 => {
                h.ncase = f.i();
                let _over1b = f.i();
                h.nbatch = f.i();
            }
            _ => {}
        }
        Ok(h)
    }
}

/// One `USRBIN` detector. `data` and `errors` are in Fortran order
/// (index `i + e1n * (j + e2n * k)`).
#[derive(Clone, Debug, PartialEq)]
pub struct BinDetector {
    pub index: i32,
    pub name: String,
    /// Mesh type (0 Cartesian, 1 R-Phi-Z, ...).
    pub mesh: i32,
    /// Scored quantity (particle or generalised particle code).
    pub kind: i32,
    pub low: [f32; 3],
    pub high: [f32; 3],
    pub n: [usize; 3],
    pub width: [f32; 3],
    pub data: Vec<f32>,
    pub errors: Option<Vec<f32>>,
}

impl BinDetector {
    /// Value of bin `(i, j, k)`.
    pub fn at(&self, i: usize, j: usize, k: usize) -> f32 {
        self.data[i + self.n[0] * (j + self.n[1] * k)]
    }
}

/// A `USRBIN` output file (pyg4ometry `Usrbin`).
#[derive(Clone, Debug, PartialEq)]
pub struct Usrbin {
    pub header: RunHeader,
    pub detectors: Vec<BinDetector>,
    pub has_statistics: bool,
}

impl Usrbin {
    pub fn read(path: impl AsRef<Path>) -> Result<Usrbin> {
        Usrbin::from_records(&FortranFile::read(path)?)
    }

    pub fn from_records(f: &FortranFile) -> Result<Usrbin> {
        let mut recs = f.records.iter().map(|r| r.1.as_slice()).peekable();
        let header = RunHeader::parse(recs.next().ok_or_else(|| err("empty file"))?)?;
        let mut detectors = vec![];
        while let Some(d) = recs.peek().filter(|d| d.len() == 86) {
            let mut h = Fields::new(d);
            let index = h.i();
            let name = h.s(10);
            let mesh = h.i();
            let kind = h.i();
            let mut low = [0.0; 3];
            let mut high = [0.0; 3];
            let mut n = [0; 3];
            let mut width = [0.0; 3];
            for a in 0..3 {
                low[a] = h.f();
                high[a] = h.f();
                n[a] = h.i().max(0) as usize;
                width[a] = h.f();
            }
            recs.next();
            let data = floats(recs.next().ok_or_else(|| err(format!("detector {name}: no data")))?);
            if data.len() != n[0] * n[1] * n[2] {
                return Err(err(format!("detector {name}: {} values for {n:?} bins", data.len())));
            }
            detectors.push(BinDetector { index, name, mesh, kind, low, high, n, width, data, errors: None });
        }
        let mut has_statistics = false;
        if let Some(d) = recs.peek() {
            if d.len() == 14 && d.starts_with(b"STATISTICS") {
                has_statistics = true;
                recs.next();
                for det in &mut detectors {
                    match recs.next() {
                        Some(e) => det.errors = Some(floats(e)),
                        None => break,
                    }
                }
            }
        }
        Ok(Usrbin { header, detectors, has_statistics })
    }
}

/// One `USRBDX` detector. `data` is in Fortran order (`ie + ne * ia`).
#[derive(Clone, Debug, PartialEq)]
pub struct BdxDetector {
    pub index: i32,
    pub name: String,
    pub kind: i32,
    pub dist: i32,
    pub region1: i32,
    pub region2: i32,
    pub area: f32,
    pub two_way: i32,
    pub fluence: i32,
    pub low_neutrons: i32,
    pub energy_low: f32,
    pub energy_high: f32,
    pub n_energy: usize,
    pub energy_width: f32,
    pub angle_low: f32,
    pub angle_high: f32,
    pub n_angle: usize,
    pub angle_width: f32,
    pub data: Vec<f32>,
    pub total: Option<(f32, f32)>,
    pub errors: Vec<Vec<f32>>,
}

/// A `USRBDX` output file (pyg4ometry `Usrbdx`).
#[derive(Clone, Debug, PartialEq)]
pub struct Usrbdx {
    pub header: RunHeader,
    pub detectors: Vec<BdxDetector>,
}

impl Usrbdx {
    pub fn read(path: impl AsRef<Path>) -> Result<Usrbdx> {
        Usrbdx::from_records(&FortranFile::read(path)?)
    }

    pub fn from_records(f: &FortranFile) -> Result<Usrbdx> {
        let mut recs = f.records.iter().map(|r| r.1.as_slice()).peekable();
        let header = RunHeader::parse(recs.next().ok_or_else(|| err("empty file"))?)?;
        let mut detectors = vec![];
        while let Some(d) = recs.peek().filter(|d| d.len() == 78) {
            let mut h = Fields::new(d);
            let mut det = BdxDetector {
                index: h.i(),
                name: h.s(10),
                kind: h.i(),
                dist: h.i(),
                region1: h.i(),
                region2: h.i(),
                area: h.f(),
                two_way: h.i(),
                fluence: h.i(),
                low_neutrons: h.i(),
                energy_low: h.f(),
                energy_high: h.f(),
                n_energy: h.i().max(0) as usize,
                energy_width: h.f(),
                angle_low: h.f(),
                angle_high: h.f(),
                n_angle: h.i().max(0) as usize,
                angle_width: h.f(),
                data: vec![],
                total: None,
                errors: vec![],
            };
            recs.next();
            det.data = floats(recs.next().ok_or_else(|| err(format!("detector {}: no data", det.name)))?);
            detectors.push(det);
        }
        if let Some(d) = recs.peek() {
            if d.len() == 14 && d.starts_with(b"STATISTICS") {
                recs.next();
                for det in &mut detectors {
                    let Some(t) = recs.next() else { break };
                    let t = floats(t);
                    if t.len() >= 2 {
                        det.total = Some((t[0], t[1]));
                    }
                    for _ in 0..6 {
                        if let Some(e) = recs.next() {
                            det.errors.push(floats(e));
                        }
                    }
                }
            }
        }
        Ok(Usrbdx { header, detectors })
    }
}

/// A track segment of an `MGDRAW` dump: particle `jtrack`, energy,
/// weight, the `ntrack + 1` points (cm) and the `mtrack` deposits.
#[derive(Clone, Debug, PartialEq)]
pub struct DumpTrack {
    pub particle: i32,
    pub energy: f32,
    pub weight: f32,
    pub points: Vec<[f32; 3]>,
    pub deposits: Vec<f32>,
    pub cumulative_length: f32,
}

/// A point energy deposition (`icode`, x, y, z, deposit).
#[derive(Clone, Debug, PartialEq)]
pub struct DumpEnergy {
    pub code: i32,
    pub particle: i32,
    pub energy: f32,
    pub weight: f32,
    pub values: [f32; 4],
}

/// Primaries of an event (one per stack entry: id and 8 floats).
#[derive(Clone, Debug, PartialEq)]
pub struct DumpSource {
    pub ncase: i32,
    pub total_kinetic_energy: f32,
    pub weight: f32,
    pub primaries: Vec<(i32, [f32; 8])>,
}

/// One event of a dump.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DumpEvent {
    pub source: Vec<DumpSource>,
    pub tracks: Vec<DumpTrack>,
    pub energy: Vec<DumpEnergy>,
}

/// An `MGDRAW` / `USERDUMP` collision tape (pyg4ometry `Usrdump`).
#[derive(Clone, Debug)]
pub struct Usrdump {
    file: FortranFile,
    /// Record index of each event start (a source header).
    pub event_starts: Vec<usize>,
}

impl Usrdump {
    pub fn read(path: impl AsRef<Path>) -> Result<Usrdump> {
        Usrdump::from_records(FortranFile::read(path)?)
    }

    pub fn from_records(file: FortranFile) -> Result<Usrdump> {
        let mut event_starts = vec![];
        let mut i = 0;
        while i < file.records.len() {
            let d = &file.records[i].1;
            if d.len() != 20 {
                return Err(err(format!("record {i}: expected a 20 byte dump header, got {}", d.len())));
            }
            if Fields::new(d).i() < 0 {
                event_starts.push(i);
            }
            i += 2;
        }
        Ok(Usrdump { file, event_starts })
    }

    pub fn n_events(&self) -> usize {
        self.event_starts.len()
    }

    /// Decode event `n`.
    pub fn event(&self, n: usize) -> Result<DumpEvent> {
        let start = *self.event_starts.get(n).ok_or_else(|| err(format!("event {n} out of range")))?;
        let end = self.event_starts.get(n + 1).copied().unwrap_or(self.file.records.len());
        let mut ev = DumpEvent::default();
        let mut i = start;
        while i < end {
            let mut h = Fields::new(&self.file.records[i].1);
            let (nd, md, jd, ed, wd) = (h.i(), h.i(), h.i(), h.f(), h.f());
            let body = self.file.records.get(i + 1).map(|r| r.1.as_slice()).ok_or_else(|| err("missing dump data record"))?;
            let v = floats(body);
            if nd > 0 {
                let np = nd as usize + 1;
                let need = 3 * np + md.max(0) as usize + 1;
                if v.len() < need {
                    return Err(err(format!("track record with {} values, expected {need}", v.len())));
                }
                ev.tracks.push(DumpTrack {
                    particle: jd,
                    energy: ed,
                    weight: wd,
                    points: (0..np).map(|k| [v[3 * k], v[3 * k + 1], v[3 * k + 2]]).collect(),
                    deposits: v[3 * np..3 * np + md.max(0) as usize].to_vec(),
                    cumulative_length: v[need - 1],
                });
            } else if nd == 0 {
                if v.len() < 4 {
                    return Err(err("short energy deposition record"));
                }
                ev.energy.push(DumpEnergy { code: md, particle: jd, energy: ed, weight: wd, values: [v[0], v[1], v[2], v[3]] });
            } else {
                let mut f = Fields::new(body);
                let mut primaries = vec![];
                for _ in 0..md.max(0) {
                    if f.p + 36 > body.len() {
                        return Err(err("short source record"));
                    }
                    let id = f.i();
                    let mut x = [0.0; 8];
                    x.iter_mut().for_each(|e| *e = f.f());
                    primaries.push((id, x));
                }
                ev.source.push(DumpSource { ncase: -nd, total_kinetic_energy: ed, weight: wd, primaries });
            }
            i += 2;
        }
        Ok(ev)
    }
}
