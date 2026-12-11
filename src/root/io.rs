//! Minimal pure-Rust ROOT file reader: file header, directory keys,
//! decompression (zlib, LZ4, ZSTD, XZ/LZMA) and streamer-driven object
//! deserialisation into a dynamic object graph.

use crate::error::{Error, Result};
use indexmap::IndexMap;
use std::collections::HashMap;

fn bad(m: impl Into<String>) -> Error {
    Error::Invalid(format!("ROOT: {}", m.into()))
}

// ------------------------------------------------------------------ cursor

/// Big-endian reader over a byte slice.
#[derive(Clone)]
pub struct Cursor<'a> {
    pub data: &'a [u8],
    pub pos: usize,
}

impl<'a> Cursor<'a> {
    pub fn new(data: &'a [u8], pos: usize) -> Self {
        Cursor { data, pos }
    }
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if self.pos + n > self.data.len() {
            return Err(bad(format!("read past end of buffer ({} + {n} > {})", self.pos, self.data.len())));
        }
        let s = &self.data[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }
    pub fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    pub fn i8(&mut self) -> Result<i8> {
        Ok(self.u8()? as i8)
    }
    pub fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_be_bytes(self.take(2)?.try_into().unwrap()))
    }
    pub fn i16(&mut self) -> Result<i16> {
        Ok(self.u16()? as i16)
    }
    pub fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_be_bytes(self.take(4)?.try_into().unwrap()))
    }
    pub fn i32(&mut self) -> Result<i32> {
        Ok(self.u32()? as i32)
    }
    pub fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_be_bytes(self.take(8)?.try_into().unwrap()))
    }
    pub fn i64(&mut self) -> Result<i64> {
        Ok(self.u64()? as i64)
    }
    pub fn f32(&mut self) -> Result<f32> {
        Ok(f32::from_bits(self.u32()?))
    }
    pub fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_bits(self.u64()?))
    }
    /// TString: one length byte (255: followed by a 4-byte length).
    pub fn tstring(&mut self) -> Result<String> {
        let mut n = self.u8()? as usize;
        if n == 255 {
            n = self.u32()? as usize;
        }
        Ok(String::from_utf8_lossy(self.take(n)?).into_owned())
    }
    /// NUL-terminated string.
    pub fn cstring(&mut self) -> Result<String> {
        let st = self.pos;
        while self.pos < self.data.len() && self.data[self.pos] != 0 {
            self.pos += 1;
        }
        let s = String::from_utf8_lossy(&self.data[st..self.pos]).into_owned();
        self.pos += 1;
        Ok(s)
    }
}

// --------------------------------------------------------------- the file

/// A key of a ROOT directory.
#[derive(Clone, Debug)]
pub struct Key {
    pub nbytes: u32,
    pub version: i16,
    pub objlen: u32,
    pub keylen: u16,
    pub cycle: i16,
    pub seek_key: u64,
    pub seek_pdir: u64,
    pub class_name: String,
    pub name: String,
    pub title: String,
}

fn read_key(c: &mut Cursor) -> Result<Key> {
    let nbytes = c.i32()? as u32;
    let version = c.i16()?;
    let objlen = c.i32()? as u32;
    let _datime = c.u32()?;
    let keylen = c.i16()? as u16;
    let cycle = c.i16()?;
    let (seek_key, seek_pdir) = if version > 1000 { (c.i64()? as u64, c.i64()? as u64) } else { (c.i32()? as u64, c.i32()? as u64) };
    let class_name = c.tstring()?;
    let name = c.tstring()?;
    let title = c.tstring()?;
    Ok(Key { nbytes, version, objlen, keylen, cycle, seek_key, seek_pdir, class_name, name, title })
}

/// Decompress ROOT compression blocks until `out_len` bytes are produced.
pub fn decompress(data: &[u8], out_len: usize) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(out_len);
    let mut pos = 0;
    while out.len() < out_len {
        if pos + 9 > data.len() {
            return Err(bad("truncated compressed block"));
        }
        let h = &data[pos..pos + 9];
        let csize = h[3] as usize | (h[4] as usize) << 8 | (h[5] as usize) << 16;
        let usize_ = h[6] as usize | (h[7] as usize) << 8 | (h[8] as usize) << 16;
        let payload = data.get(pos + 9..pos + 9 + csize).ok_or_else(|| bad("truncated compressed block"))?;
        let block = match &h[0..2] {
            b"ZL" => miniz_oxide::inflate::decompress_to_vec_zlib(payload)
                .or_else(|_| miniz_oxide::inflate::decompress_to_vec(payload))
                .map_err(|e| bad(format!("zlib: {e:?}")))?,
            b"L4" => {
                // 8-byte xxhash checksum, then an LZ4 block
                let b = payload.get(8..).ok_or_else(|| bad("truncated LZ4 block"))?;
                lz4_flex::block::decompress(b, usize_).map_err(|e| bad(format!("lz4: {e}")))?
            }
            b"ZS" => {
                use std::io::Read;
                let mut d = ruzstd::decoding::StreamingDecoder::new(payload).map_err(|e| bad(format!("zstd: {e}")))?;
                let mut v = Vec::with_capacity(usize_);
                d.read_to_end(&mut v).map_err(|e| bad(format!("zstd: {e}")))?;
                v
            }
            b"XZ" => {
                let mut v = Vec::with_capacity(usize_);
                lzma_rs::xz_decompress(&mut std::io::Cursor::new(payload), &mut v).map_err(|e| bad(format!("xz: {e:?}")))?;
                v
            }
            b"CS" => return Err(Error::Unsupported("ROOT: old 'CS' compression algorithm".into())),
            a => return Err(bad(format!("unknown compression algorithm {:?}", String::from_utf8_lossy(a)))),
        };
        if block.len() != usize_ {
            return Err(bad("decompressed block has the wrong size"));
        }
        out.extend_from_slice(&block);
        pos += 9 + csize;
    }
    Ok(out)
}

/// An open ROOT file (read fully into memory).
pub struct RootFile {
    pub data: Vec<u8>,
    pub version: i32,
    pub keys: Vec<Key>,
    pub infos: Streamers,
}

impl RootFile {
    pub fn open(path: impl AsRef<std::path::Path>) -> Result<RootFile> {
        Self::from_bytes(std::fs::read(path)?)
    }

    pub fn from_bytes(data: Vec<u8>) -> Result<RootFile> {
        if data.len() < 64 || &data[0..4] != b"root" {
            return Err(bad("not a ROOT file"));
        }
        let mut c = Cursor::new(&data, 4);
        let version = c.i32()?;
        let begin = c.i32()? as usize;
        let big = version > 1_000_000;
        let (_end, _seek_free) = if big { (c.i64()? as u64, c.i64()? as u64) } else { (c.i32()? as u64, c.i32()? as u64) };
        let _nbytes_free = c.i32()?;
        let _nfree = c.i32()?;
        let nbytes_name = c.i32()? as usize;
        let _units = c.u8()?;
        let _compress = c.i32()?;
        let seek_info = if big { c.i64()? as u64 } else { c.i32()? as u64 };
        // top directory record
        let mut d = Cursor::new(&data, begin + nbytes_name);
        let dversion = d.i16()?;
        let _ctime = d.u32()?;
        let _mtime = d.u32()?;
        let _nbytes_keys = d.i32()?;
        let _nbytes_name = d.i32()?;
        let (_seek_dir, _seek_parent, seek_keys) =
            if dversion > 1000 { (d.i64()? as u64, d.i64()? as u64, d.i64()? as u64) } else { (d.i32()? as u64, d.i32()? as u64, d.i32()? as u64) };
        let mut keys = Vec::new();
        if seek_keys > 0 {
            let mut k = Cursor::new(&data, seek_keys as usize);
            let kh = read_key(&mut k)?;
            let mut k = Cursor::new(&data, seek_keys as usize + kh.keylen as usize);
            let n = k.i32()?;
            for _ in 0..n {
                keys.push(read_key(&mut k)?);
            }
        }
        let mut f = RootFile { data, version, keys, infos: Streamers::default() };
        if seek_info > 0 {
            let mut k = Cursor::new(&f.data, seek_info as usize);
            let key = read_key(&mut k)?;
            let buf = f.object_bytes(&key)?;
            let mut r = ObjReader::new(&buf, key.keylen as usize, &f.infos);
            let list = r.read_class_inline("TList")?;
            let arena = r.arena;
            f.infos = Streamers::from_list(&arena, list)?;
        }
        Ok(f)
    }

    /// Uncompressed object payload of a key.
    pub fn object_bytes(&self, key: &Key) -> Result<Vec<u8>> {
        let start = key.seek_key as usize + key.keylen as usize;
        let end = key.seek_key as usize + key.nbytes as usize;
        let raw = self.data.get(start..end).ok_or_else(|| bad("key points outside the file"))?;
        if (key.nbytes - key.keylen as u32) < key.objlen {
            decompress(raw, key.objlen as usize)
        } else {
            Ok(raw.to_vec())
        }
    }

    /// Read the object of a key into an object graph; returns the graph
    /// and the id of the top object.
    pub fn read_object(&self, key: &Key) -> Result<(Arena, ObjId)> {
        let buf = self.object_bytes(key)?;
        let mut r = ObjReader::new(&buf, key.keylen as usize, &self.infos);
        let id = r.read_class_inline(&key.class_name)?;
        Ok((r.arena, id))
    }
}

// ------------------------------------------------------------ object graph

pub type ObjId = usize;

/// A dynamically typed value of a streamed member.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    Int(i64),
    UInt(u64),
    Float(f64),
    Bool(bool),
    Str(String),
    Ints(Vec<i64>),
    Floats(Vec<f64>),
    Obj(ObjId),
    List(Vec<Value>),
    /// Content that was skipped.
    Skipped,
}

impl Value {
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Value::Int(i) => Some(*i as f64),
            Value::UInt(u) => Some(*u as f64),
            Value::Float(f) => Some(*f),
            Value::Bool(b) => Some(*b as i64 as f64),
            _ => None,
        }
    }
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Value::Int(i) => Some(*i),
            Value::UInt(u) => Some(*u as i64),
            Value::Float(f) => Some(*f as i64),
            Value::Bool(b) => Some(*b as i64),
            _ => None,
        }
    }
    pub fn as_obj(&self) -> Option<ObjId> {
        match self {
            Value::Obj(o) => Some(*o),
            _ => None,
        }
    }
    pub fn as_floats(&self) -> Option<Vec<f64>> {
        match self {
            Value::Floats(v) => Some(v.clone()),
            Value::Ints(v) => Some(v.iter().map(|x| *x as f64).collect()),
            _ => None,
        }
    }
    pub fn as_list(&self) -> Option<&[Value]> {
        match self {
            Value::List(l) => Some(l),
            _ => None,
        }
    }
}

/// A deserialised object: its class, base classes and members (base
/// class members are merged in).
#[derive(Clone, Debug, Default)]
pub struct Obj {
    pub class: String,
    pub bases: Vec<String>,
    pub fields: IndexMap<String, Value>,
}

impl Obj {
    pub fn get(&self, name: &str) -> Option<&Value> {
        self.fields.get(name)
    }
    pub fn f64(&self, name: &str) -> Option<f64> {
        self.get(name).and_then(|v| v.as_f64())
    }
    pub fn i64(&self, name: &str) -> Option<i64> {
        self.get(name).and_then(|v| v.as_i64())
    }
    pub fn obj(&self, name: &str) -> Option<ObjId> {
        self.get(name).and_then(|v| v.as_obj())
    }
    pub fn floats(&self, name: &str) -> Option<Vec<f64>> {
        self.get(name).and_then(|v| v.as_floats())
    }
    pub fn str(&self, name: &str) -> Option<&str> {
        match self.get(name) {
            Some(Value::Str(s)) => Some(s),
            _ => None,
        }
    }
    pub fn name(&self) -> &str {
        self.str("fName").unwrap_or("")
    }
    pub fn is_a(&self, class: &str) -> bool {
        self.class == class || self.bases.iter().any(|b| b == class)
    }
    pub fn bits(&self) -> u32 {
        self.i64("fBits").unwrap_or(0) as u32
    }
}

pub type Arena = Vec<Obj>;

// --------------------------------------------------------------- streamers

/// Kind of a streamer element (TStreamerElement subclass).
#[derive(Clone, Debug, PartialEq)]
pub enum ElemKind {
    Base { version: i32 },
    Basic,
    BasicPointer { count: String },
    Loop { count: String },
    Object,
    ObjectPointer,
    Any,
    AnyPointer,
    TString,
    Stl { stl_type: i32, ctype: i32 },
    StlString,
    Other,
}

#[derive(Clone, Debug)]
pub struct Element {
    pub name: String,
    pub kind: ElemKind,
    pub ty: i32,
    pub array_length: i32,
    pub type_name: String,
}

#[derive(Clone, Debug)]
pub struct StreamerInfo {
    pub name: String,
    pub version: i32,
    pub elements: Vec<Element>,
}

/// Streamer infos by class name.
#[derive(Clone, Debug, Default)]
pub struct Streamers {
    pub by_name: HashMap<String, Vec<StreamerInfo>>,
}

impl Streamers {
    fn from_list(arena: &Arena, list: ObjId) -> Result<Streamers> {
        let mut s = Streamers::default();
        let items = arena[list].get("fObjects").and_then(|v| v.as_list()).map(|l| l.to_vec()).unwrap_or_default();
        for it in items {
            let Some(id) = it.as_obj() else { continue };
            let o = &arena[id];
            if o.class != "TStreamerInfo" {
                continue;
            }
            let mut elements = Vec::new();
            if let Some(arr) = o.obj("fElements") {
                for e in arena[arr].get("fObjects").and_then(|v| v.as_list()).unwrap_or(&[]) {
                    let Some(eid) = e.as_obj() else { continue };
                    let eo = &arena[eid];
                    let count = || eo.str("fCountName").unwrap_or("").to_string();
                    let kind = match eo.class.as_str() {
                        "TStreamerBase" => ElemKind::Base { version: eo.i64("fBaseVersion").unwrap_or(-1) as i32 },
                        "TStreamerBasicType" => ElemKind::Basic,
                        "TStreamerBasicPointer" => ElemKind::BasicPointer { count: count() },
                        "TStreamerLoop" => ElemKind::Loop { count: count() },
                        "TStreamerObject" => ElemKind::Object,
                        "TStreamerObjectPointer" => ElemKind::ObjectPointer,
                        "TStreamerObjectAny" => ElemKind::Any,
                        "TStreamerObjectAnyPointer" => ElemKind::AnyPointer,
                        "TStreamerString" => ElemKind::TString,
                        "TStreamerSTL" => ElemKind::Stl { stl_type: eo.i64("fSTLtype").unwrap_or(0) as i32, ctype: eo.i64("fCtype").unwrap_or(0) as i32 },
                        "TStreamerSTLstring" => ElemKind::StlString,
                        _ => ElemKind::Other,
                    };
                    elements.push(Element {
                        name: eo.name().to_string(),
                        kind,
                        ty: eo.i64("fType").unwrap_or(0) as i32,
                        array_length: eo.i64("fArrayLength").unwrap_or(0) as i32,
                        type_name: eo.str("fTypeName").unwrap_or("").to_string(),
                    });
                }
            }
            let info = StreamerInfo { name: o.name().to_string(), version: o.i64("fClassVersion").unwrap_or(0) as i32, elements };
            s.by_name.entry(info.name.clone()).or_default().push(info);
        }
        Ok(s)
    }

    pub fn get(&self, class: &str, version: i32) -> Option<&StreamerInfo> {
        let v = self.by_name.get(class)?;
        v.iter().find(|i| i.version == version).or_else(|| if v.len() == 1 { v.first() } else { None })
    }
}

// ----------------------------------------------------------- object reader

const K_BYTE_COUNT_MASK: u32 = 0x4000_0000;
const K_NEW_CLASS_TAG: u32 = 0xFFFF_FFFF;
const K_CLASS_MASK: u32 = 0x8000_0000;
const K_MAP_OFFSET: usize = 2;
const K_IS_REFERENCED: u32 = 1 << 4;
const K_STREAMED_MEMBERWISE: i16 = 0x4000;

#[derive(Clone)]
enum Tag {
    Class(String),
    Obj(ObjId),
}

/// Reads objects from one key buffer.
pub struct ObjReader<'a> {
    c: Cursor<'a>,
    keylen: usize,
    infos: &'a Streamers,
    refs: HashMap<usize, Tag>,
    pub arena: Arena,
    depth: usize,
}

impl<'a> ObjReader<'a> {
    pub fn new(buf: &'a [u8], keylen: usize, infos: &'a Streamers) -> Self {
        ObjReader { c: Cursor::new(buf, 0), keylen, infos, refs: HashMap::new(), arena: Vec::new(), depth: 0 }
    }

    fn disp(&self) -> usize {
        self.c.pos + self.keylen
    }

    /// Version header; returns (version, end position if a byte count was
    /// present).
    fn version(&mut self) -> Result<(i16, Option<usize>)> {
        let st = self.c.pos;
        let bcnt = self.c.u32()?;
        if bcnt & K_BYTE_COUNT_MASK != 0 {
            let v = self.c.i16()?;
            Ok((v, Some(st + 4 + (bcnt & !K_BYTE_COUNT_MASK) as usize)))
        } else {
            self.c.pos = st;
            Ok((self.c.i16()?, None))
        }
    }

    fn new_obj(&mut self, class: &str) -> ObjId {
        self.arena.push(Obj { class: class.to_string(), ..Default::default() });
        self.arena.len() - 1
    }

    fn set(&mut self, id: ObjId, name: &str, v: Value) {
        self.arena[id].fields.insert(name.to_string(), v);
    }

    /// Read an embedded object of `class` (with its version header) into a
    /// new arena entry.
    pub fn read_class_inline(&mut self, class: &str) -> Result<ObjId> {
        let id = self.new_obj(class);
        self.read_class_into(class, id)?;
        Ok(id)
    }

    /// `ReadObjectAny`: object pointer with class tags and references.
    pub fn read_object_any(&mut self) -> Result<Value> {
        let beg = self.disp();
        let bcnt = self.c.u32()?;
        let (tag, start, end) = if bcnt & K_BYTE_COUNT_MASK == 0 || bcnt == K_NEW_CLASS_TAG {
            (bcnt, 0, None)
        } else {
            let start = self.disp();
            let end = self.c.pos + (bcnt & !K_BYTE_COUNT_MASK) as usize;
            (self.c.u32()?, start, Some(end))
        };
        if tag & K_CLASS_MASK == 0 {
            if tag == 0 {
                return Ok(Value::Null);
            }
            return Ok(match self.refs.get(&(tag as usize)) {
                Some(Tag::Obj(o)) => Value::Obj(*o),
                _ => Value::Skipped,
            });
        }
        let class = if tag == K_NEW_CLASS_TAG {
            let name = self.c.cstring()?;
            self.refs.insert(start + K_MAP_OFFSET, Tag::Class(name.clone()));
            name
        } else {
            let r = (tag & !K_CLASS_MASK) as usize;
            match self.refs.get(&r) {
                Some(Tag::Class(c)) => c.clone(),
                _ => return Err(bad(format!("unknown class reference {r}"))),
            }
        };
        let id = self.new_obj(&class);
        self.refs.insert(beg + K_MAP_OFFSET, Tag::Obj(id));
        match self.read_class_into(&class, id) {
            Ok(()) => {}
            Err(e) => {
                // skip what we cannot read when the extent is known
                match end {
                    Some(e2) if e2 <= self.c.data.len() => {
                        self.arena[id].fields.insert("__error".into(), Value::Str(e.to_string()));
                    }
                    _ => return Err(e),
                }
            }
        }
        if let Some(e) = end {
            self.c.pos = e;
        }
        Ok(Value::Obj(id))
    }

    fn read_tobject(&mut self, id: ObjId) -> Result<()> {
        let (_v, end) = self.version()?;
        let uid = self.c.u32()?;
        let bits = self.c.u32()?;
        if bits & K_IS_REFERENCED != 0 {
            self.c.u16()?;
        }
        self.set(id, "fUniqueID", Value::UInt(uid as u64));
        self.set(id, "fBits", Value::UInt(bits as u64));
        if let Some(e) = end {
            self.c.pos = e;
        }
        Ok(())
    }

    /// Read the members of `class` (with version header) into object `id`.
    fn read_class_into(&mut self, class: &str, id: ObjId) -> Result<()> {
        self.depth += 1;
        if self.depth > 2000 {
            return Err(bad("object nesting too deep"));
        }
        let r = self.read_class_body(class, id);
        self.depth -= 1;
        r
    }

    fn read_class_body(&mut self, class: &str, id: ObjId) -> Result<()> {
        match class {
            "TObject" => return self.read_tobject(id),
            "TString" => {
                let s = self.c.tstring()?;
                self.set(id, "fString", Value::Str(s));
                return Ok(());
            }
            "TNamed" => {
                let (_, end) = self.version()?;
                self.read_tobject(id)?;
                let n = self.c.tstring()?;
                let t = self.c.tstring()?;
                self.set(id, "fName", Value::Str(n));
                self.set(id, "fTitle", Value::Str(t));
                if let Some(e) = end {
                    self.c.pos = e;
                }
                return Ok(());
            }
            "TObjString" => {
                let (_, end) = self.version()?;
                self.read_tobject(id)?;
                let s = self.c.tstring()?;
                self.set(id, "fString", Value::Str(s));
                if let Some(e) = end {
                    self.c.pos = e;
                }
                return Ok(());
            }
            "TList" | "THashList" | "TSortedList" => {
                let (v, end) = self.version()?;
                if v > 3 {
                    self.read_tobject(id)?;
                    let n = self.c.tstring()?;
                    self.set(id, "fName", Value::Str(n));
                }
                let n = self.c.i32()?;
                let mut items = Vec::new();
                for _ in 0..n {
                    items.push(self.read_object_any()?);
                    let nch = self.c.u8()? as usize;
                    if nch > 0 {
                        self.c.take(nch)?;
                    }
                }
                self.set(id, "fObjects", Value::List(items));
                if let Some(e) = end {
                    self.c.pos = e;
                }
                return Ok(());
            }
            "TObjArray" | "TRefArray" => {
                let (v, end) = self.version()?;
                if v > 2 {
                    self.read_tobject(id)?;
                }
                if v > 1 {
                    let n = self.c.tstring()?;
                    self.set(id, "fName", Value::Str(n));
                }
                let n = self.c.i32()?;
                let _lower = self.c.i32()?;
                let mut items = Vec::new();
                for _ in 0..n {
                    items.push(self.read_object_any()?);
                }
                self.set(id, "fObjects", Value::List(items));
                if let Some(e) = end {
                    self.c.pos = e;
                }
                return Ok(());
            }
            "TArrayD" | "TArrayF" | "TArrayI" | "TArrayS" | "TArrayC" | "TArrayL" | "TArrayL64" => {
                let n = self.c.i32()?.max(0) as usize;
                let v = match class {
                    "TArrayD" => Value::Floats((0..n).map(|_| self.c.f64()).collect::<Result<_>>()?),
                    "TArrayF" => Value::Floats((0..n).map(|_| self.c.f32().map(|x| x as f64)).collect::<Result<_>>()?),
                    "TArrayI" => Value::Ints((0..n).map(|_| self.c.i32().map(|x| x as i64)).collect::<Result<_>>()?),
                    "TArrayS" => Value::Ints((0..n).map(|_| self.c.i16().map(|x| x as i64)).collect::<Result<_>>()?),
                    "TArrayC" => Value::Ints((0..n).map(|_| self.c.i8().map(|x| x as i64)).collect::<Result<_>>()?),
                    _ => Value::Ints((0..n).map(|_| self.c.i64()).collect::<Result<_>>()?),
                };
                self.set(id, "fArray", v);
                return Ok(());
            }
            _ => {}
        }
        // TStreamerElement family: needed before streamer infos are known
        if class.starts_with("TStreamer") && class != "TStreamerInfo" && self.infos.get(class, 0).is_none() {
            return self.read_streamer_element(class, id);
        }
        if class == "TStreamerInfo" && !self.infos.by_name.contains_key("TStreamerInfo") {
            let (_, end) = self.version()?;
            self.read_class_into("TNamed", id)?;
            let ck = self.c.u32()?;
            let cv = self.c.i32()?;
            self.set(id, "fCheckSum", Value::UInt(ck as u64));
            self.set(id, "fClassVersion", Value::Int(cv as i64));
            let el = self.read_object_any()?;
            self.set(id, "fElements", el);
            if let Some(e) = end {
                self.c.pos = e;
            }
            return Ok(());
        }
        let (version, end) = self.version()?;
        let info = self.infos.get(class, version as i32).cloned().ok_or_else(|| Error::Unsupported(format!("ROOT: no streamer for class {class} version {version}")))?;
        let r = self.read_members(&info, id);
        if let Err(e) = r {
            match end {
                Some(_) => {
                    self.set(id, "__error", Value::Str(e.to_string()));
                }
                None => return Err(e),
            }
        }
        if let Some(e) = end {
            self.c.pos = e;
        }
        Ok(())
    }

    fn read_streamer_element(&mut self, class: &str, id: ObjId) -> Result<()> {
        if class == "TStreamerSTLstring" {
            let (_, end) = self.version()?;
            self.read_streamer_element("TStreamerSTL", id)?;
            if let Some(e) = end {
                self.c.pos = e;
            }
            return Ok(());
        }
        let (_v, end) = self.version()?;
        // TStreamerElement base
        let (ev, eend) = self.version()?;
        self.read_class_into("TNamed", id)?;
        let ty = self.c.i32()?;
        let size = self.c.i32()?;
        let alen = self.c.i32()?;
        let adim = self.c.i32()?;
        if ev == 1 {
            let n = self.c.i32()?;
            for _ in 0..n {
                self.c.i32()?;
            }
        } else {
            for _ in 0..5 {
                self.c.i32()?;
            }
        }
        let tname = self.c.tstring()?;
        let ty = if ty == 11 && (tname == "Bool_t" || tname == "bool") { 18 } else { ty };
        if ev == 3 {
            self.c.f64()?;
            self.c.f64()?;
            self.c.f64()?;
        }
        if let Some(e) = eend {
            self.c.pos = e;
        }
        self.set(id, "fType", Value::Int(ty as i64));
        self.set(id, "fSize", Value::Int(size as i64));
        self.set(id, "fArrayLength", Value::Int(alen as i64));
        self.set(id, "fArrayDim", Value::Int(adim as i64));
        self.set(id, "fTypeName", Value::Str(tname));
        match class {
            "TStreamerBase" => {
                if _v >= 3 {
                    let bv = self.c.i32()?;
                    self.set(id, "fBaseVersion", Value::Int(bv as i64));
                }
            }
            "TStreamerBasicPointer" | "TStreamerLoop" => {
                let cv = self.c.i32()?;
                let cn = self.c.tstring()?;
                let cc = self.c.tstring()?;
                self.set(id, "fCountVersion", Value::Int(cv as i64));
                self.set(id, "fCountName", Value::Str(cn));
                self.set(id, "fCountClass", Value::Str(cc));
            }
            "TStreamerSTL" => {
                let st = self.c.i32()?;
                let ct = self.c.i32()?;
                self.set(id, "fSTLtype", Value::Int(st as i64));
                self.set(id, "fCtype", Value::Int(ct as i64));
            }
            _ => {}
        }
        if let Some(e) = end {
            self.c.pos = e;
        }
        Ok(())
    }

    fn basic(&mut self, ty: i32) -> Result<Value> {
        Ok(match ty {
            1 => Value::Int(self.c.i8()? as i64),
            2 => Value::Int(self.c.i16()? as i64),
            3 | 6 => Value::Int(self.c.i32()? as i64),
            4 | 16 => Value::Int(self.c.i64()?),
            5 => Value::Float(self.c.f32()? as f64),
            8 => Value::Float(self.c.f64()?),
            9 => Value::Float(self.c.f32()? as f64),
            11 => Value::UInt(self.c.u8()? as u64),
            12 => Value::UInt(self.c.u16()? as u64),
            13 | 15 => Value::UInt(self.c.u32()? as u64),
            14 | 17 => Value::UInt(self.c.u64()?),
            18 => Value::Bool(self.c.u8()? != 0),
            19 => Value::Float(self.c.f32()? as f64),
            t => return Err(Error::Unsupported(format!("ROOT: basic type {t}"))),
        })
    }

    fn basic_array(&mut self, ty: i32, n: usize) -> Result<Value> {
        let vals: Vec<Value> = (0..n).map(|_| self.basic(ty)).collect::<Result<_>>()?;
        Ok(match ty {
            5 | 8 | 9 | 19 => Value::Floats(vals.iter().map(|v| v.as_f64().unwrap()).collect()),
            _ => Value::Ints(vals.iter().map(|v| v.as_i64().unwrap()).collect()),
        })
    }

    fn read_members(&mut self, info: &StreamerInfo, id: ObjId) -> Result<()> {
        for el in &info.elements {
            let v = self.read_element(el, id)?;
            if let Some(v) = v {
                self.set(id, &el.name, v);
            }
        }
        Ok(())
    }

    /// Read one member; `None` for bases (merged into `id`).
    fn read_element(&mut self, el: &Element, id: ObjId) -> Result<Option<Value>> {
        let ty = el.ty;
        match &el.kind {
            ElemKind::Base { .. } => {
                self.read_class_into(&el.name, id)?;
                let n = el.name.clone();
                self.arena[id].bases.push(n);
                return Ok(None);
            }
            ElemKind::Basic => {
                if (21..40).contains(&ty) {
                    return Ok(Some(self.basic_array(ty - 20, el.array_length.max(1) as usize)?));
                }
                return Ok(Some(self.basic(ty)?));
            }
            ElemKind::BasicPointer { count } => {
                let flag = self.c.u8()?;
                if flag == 0 {
                    return Ok(Some(Value::Null));
                }
                let n = self.arena[id].i64(count).unwrap_or(0).max(0) as usize;
                let t = if ty > 40 { ty - 40 } else { ty };
                return Ok(Some(self.basic_array(t, n)?));
            }
            ElemKind::TString => return Ok(Some(Value::Str(self.c.tstring()?))),
            ElemKind::StlString => {
                // std::string: version header then TString-like payload
                let (_, end) = self.version()?;
                let s = self.c.tstring()?;
                if let Some(e) = end {
                    self.c.pos = e;
                }
                return Ok(Some(Value::Str(s)));
            }
            _ => {}
        }
        let is_arr = (81..=91).contains(&ty);
        let n = if is_arr { el.array_length.max(1) as usize } else { 1 };
        let base_ty = if is_arr { ty - 20 } else { ty };
        let class = el.type_name.trim_end_matches('*').trim().to_string();
        let mut vals = Vec::new();
        match (&el.kind, base_ty) {
            (ElemKind::Loop { count }, _) => {
                let cnt = self.arena[id].i64(count).unwrap_or(0).max(0) as usize;
                let (_, end) = self.version()?;
                let ptrptr = el.type_name.contains("**");
                let cls = el.type_name.trim_end_matches('*').trim().to_string();
                let mut items = Vec::new();
                for _ in 0..cnt {
                    if ptrptr {
                        items.push(self.read_object_any()?);
                    } else {
                        items.push(Value::Obj(self.read_class_inline(&cls)?));
                    }
                }
                if let Some(e) = end {
                    self.c.pos = e;
                }
                return Ok(Some(Value::List(items)));
            }
            (ElemKind::Stl { stl_type, ctype }, _) => return self.read_stl(el, *stl_type, *ctype).map(Some),
            // `//->` pointers (kObjectp, kAnyp) are streamed in place
            (_, 61) | (_, 62) | (_, 63) | (_, 68) | (ElemKind::Object, _) | (ElemKind::Any, _) => {
                for _ in 0..n {
                    if class == "TString" {
                        vals.push(Value::Str(self.c.tstring()?));
                    } else {
                        vals.push(Value::Obj(self.read_class_inline(&class)?));
                    }
                }
            }
            (_, 64) | (_, 69) | (ElemKind::ObjectPointer, _) | (ElemKind::AnyPointer, _) => {
                for _ in 0..n {
                    vals.push(self.read_object_any()?);
                }
            }
            (_, 65) => {
                for _ in 0..n {
                    vals.push(Value::Str(self.c.tstring()?));
                }
            }
            (_, 66) => {
                self.read_tobject(id)?;
                return Ok(None);
            }
            (_, 67) => {
                self.read_class_into("TNamed", id)?;
                return Ok(None);
            }
            (_, 500) | (_, 501) => {
                // custom streamer: version header with byte count
                let (_, end) = self.version()?;
                match end {
                    Some(e) => self.c.pos = e,
                    None => return Err(Error::Unsupported(format!("ROOT: member {} with custom streamer", el.name))),
                }
                return Ok(Some(Value::Skipped));
            }
            _ => return Err(Error::Unsupported(format!("ROOT: member {} of type {ty} ({})", el.name, el.type_name))),
        }
        Ok(Some(if !is_arr { vals.pop().unwrap() } else { Value::List(vals) }))
    }

    /// STL containers: vectors of basic types or classes; other
    /// containers are skipped using their byte count.
    fn read_stl(&mut self, el: &Element, stl_type: i32, ctype: i32) -> Result<Value> {
        let (v, end) = self.version()?;
        let Some(end) = end else {
            return Err(Error::Unsupported(format!("ROOT: STL member {} without byte count", el.name)));
        };
        let res = (|| -> Result<Value> {
            if stl_type != 1 {
                return Ok(Value::Skipped);
            }
            let inner = el.type_name.trim();
            let inner = inner.strip_prefix("vector<").or_else(|| inner.strip_prefix("std::vector<")).unwrap_or(inner);
            let inner = inner.trim_end_matches('>').trim().to_string();
            if ctype > 0 && ctype < 20 {
                let n = self.c.i32()?.max(0) as usize;
                return self.basic_array(ctype, n);
            }
            if v & K_STREAMED_MEMBERWISE != 0 {
                let cv = self.c.i16()?;
                if cv == 0 {
                    self.c.u32()?;
                }
                let n = self.c.i32()?.max(0) as usize;
                let info = self.infos.get(&inner, cv as i32).cloned().ok_or_else(|| Error::Unsupported(format!("ROOT: no streamer for {inner}")))?;
                let ids: Vec<ObjId> = (0..n).map(|_| self.new_obj(&inner)).collect();
                for e in &info.elements {
                    for &oid in &ids {
                        if let Some(val) = self.read_element(e, oid)? {
                            self.set(oid, &e.name, val);
                        }
                    }
                }
                return Ok(Value::List(ids.into_iter().map(Value::Obj).collect()));
            }
            let n = self.c.i32()?.max(0) as usize;
            let mut items = Vec::new();
            for _ in 0..n {
                items.push(Value::Obj(self.read_class_inline(&inner)?));
            }
            Ok(Value::List(items))
        })();
        self.c.pos = end;
        Ok(res.unwrap_or(Value::Skipped))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn zl_block(data: &[u8]) -> Vec<u8> {
        let c = miniz_oxide::deflate::compress_to_vec_zlib(data, 6);
        let mut out = b"ZL\x08".to_vec();
        for n in [c.len(), data.len()] {
            out.extend_from_slice(&[(n & 0xff) as u8, ((n >> 8) & 0xff) as u8, ((n >> 16) & 0xff) as u8]);
        }
        out.extend_from_slice(&c);
        out
    }

    #[test]
    fn zlib_blocks() {
        let a: Vec<u8> = (0..5000u32).map(|i| (i * 7 % 251) as u8).collect();
        let b: Vec<u8> = (0..3000u32).map(|i| (i % 13) as u8).collect();
        let mut buf = zl_block(&a);
        buf.extend(zl_block(&b));
        let out = decompress(&buf, a.len() + b.len()).unwrap();
        assert_eq!(&out[..a.len()], &a[..]);
        assert_eq!(&out[a.len()..], &b[..]);
    }

    #[test]
    fn object_references() {
        // TList (no streamer info needed) holding the same TObjString twice:
        // the second entry is a reference to the first
        let mut d: Vec<u8> = Vec::new();
        let be32 = |d: &mut Vec<u8>, x: u32| d.extend_from_slice(&x.to_be_bytes());
        let keylen = 100usize;
        // TList header: byte count (patched below) + version 5
        be32(&mut d, 0);
        d.extend_from_slice(&5i16.to_be_bytes());
        // TObject: version 1, uid, bits
        d.extend_from_slice(&1i16.to_be_bytes());
        be32(&mut d, 0);
        be32(&mut d, 0x0300_0000);
        d.push(0); // fName ""
        be32(&mut d, 2); // two entries
        let obj_pos = d.len();
        // first entry: new class TObjString
        be32(&mut d, 0); // byte count, patched
        be32(&mut d, 0xFFFF_FFFF);
        d.extend_from_slice(b"TObjString\0");
        let body = d.len();
        be32(&mut d, 0); // TObjString byte count, patched
        d.extend_from_slice(&1i16.to_be_bytes());
        d.extend_from_slice(&1i16.to_be_bytes());
        be32(&mut d, 0);
        be32(&mut d, 0x0300_0000);
        d.push(5);
        d.extend_from_slice(b"hello");
        let n = (d.len() - body - 4) as u32;
        d[body..body + 4].copy_from_slice(&(n | 0x4000_0000).to_be_bytes());
        let n = (d.len() - obj_pos - 4) as u32;
        d[obj_pos..obj_pos + 4].copy_from_slice(&(n | 0x4000_0000).to_be_bytes());
        d.push(0); // option
        // second entry: reference to the first object
        be32(&mut d, (obj_pos + keylen + 2) as u32);
        d.push(0);
        let n = (d.len() - 4) as u32;
        d[0..4].copy_from_slice(&(n | 0x4000_0000).to_be_bytes());

        let infos = Streamers::default();
        let mut r = ObjReader::new(&d, keylen, &infos);
        let id = r.read_class_inline("TList").unwrap();
        let items = r.arena[id].get("fObjects").unwrap().as_list().unwrap().to_vec();
        assert_eq!(items.len(), 2);
        assert_eq!(items[0], items[1]);
        let o = &r.arena[items[0].as_obj().unwrap()];
        assert_eq!(o.class, "TObjString");
        assert_eq!(o.str("fString"), Some("hello"));
    }
}
