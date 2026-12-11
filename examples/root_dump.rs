//! Dump keys, streamer classes and the object tree of a ROOT file.
use rsg4ometry::root::io::{RootFile, Value};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let f = RootFile::open(&a[1]).unwrap();
    println!("version {}", f.version);
    for k in &f.keys {
        println!("key {} {} {} cycle {}", k.class_name, k.name, k.title, k.cycle);
    }
    let mut cl: Vec<_> = f.infos.by_name.keys().cloned().collect();
    cl.sort();
    println!("streamers: {cl:?}");
    if let Ok(c) = std::env::var("CLASS") {
        for i in f.infos.by_name.get(&c).into_iter().flatten() {
            println!("{} v{}", i.name, i.version);
            for e in &i.elements {
                println!("   {:24} ty {:4} n {:3} {:30} {:?}", e.name, e.ty, e.array_length, e.type_name, e.kind);
            }
        }
    }
    if let Some(k) = f.keys.iter().find(|k| k.class_name == "TGeoManager") {
        let (arena, top) = f.read_object(k).unwrap();
        println!("{} objects", arena.len());
        if let Ok(pat) = std::env::var("FIND") {
            for (i, o) in arena.iter().enumerate() {
                if o.class.contains(&pat) {
                    println!("[{i}] {} {:?}", o.class, o.fields.iter().map(|(k, v)| format!("{k}={}", &format!("{v:?}")[..format!("{v:?}").len().min(60)])).collect::<Vec<_>>());
                }
            }
            return;
        }
        let depth: usize = a.get(2).map(|x| x.parse().unwrap()).unwrap_or(1);
        fn show(arena: &[rsg4ometry::root::io::Obj], id: usize, d: usize, max: usize, seen: &mut std::collections::HashSet<usize>) {
            let o = &arena[id];
            let pad = "  ".repeat(d);
            println!("{pad}[{id}] {} {:?}", o.class, o.bases);
            if !seen.insert(id) || d >= max {
                return;
            }
            for (k, v) in &o.fields {
                match v {
                    Value::Obj(c) => {
                        println!("{pad}  {k}:");
                        show(arena, *c, d + 2, max, seen);
                    }
                    Value::List(l) if l.iter().any(|x| matches!(x, Value::Obj(_))) => {
                        println!("{pad}  {k}: list[{}]", l.len());
                        for x in l.iter().take(6) {
                            if let Value::Obj(c) = x {
                                show(arena, *c, d + 2, max, seen);
                            }
                        }
                    }
                    _ => {
                        let s = format!("{v:?}");
                        println!("{pad}  {k} = {}", &s[..s.len().min(150)]);
                    }
                }
            }
        }
        show(&arena, top, 0, depth, &mut Default::default());
    }
}
