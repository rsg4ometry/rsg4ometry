use rsg4ometry::fluka;
use rsg4ometry::mesh::Mesher;

#[test]
fn coplanar_zone_not_null() {
    let src = "TITLE\n\nGEOBEGIN                                                              COMBNAME\n    0    0\n\
RPP a1    -225 225 0 300 -35754 4425\n\
RPP a4    -225 225 0 500 -80 695\n\
RPP r1    -28.2845 28.2845 -28.2845 28.2845 -35755 4464\n\
END\n\
R1           5 +r1 +a1 -a4\n\
END\nGEOEND\nASSIGNMA        IRON        R1\n";
    let f = fluka::read_str(src).unwrap();
    let c = fluka::to_geant4(&f, &Default::default()).unwrap();
    assert!(c.warnings.is_empty(), "{:?}", c.warnings);
    let m = Mesher::new(&c.model);
    let v = m.solid(&c.model.logical_volumes["R1_lv"].solid).unwrap().volume();
    // r1 ∩ a1: 56.569 x 28.2845 cm over z in [-35754, 4425] cm, minus the
    // 775 cm long slice of a4 (all in mm)
    let exact = 565.69 * 282.845 * ((44250.0 + 357540.0) - 7750.0);
    assert!((v - exact).abs() / exact < 1e-3, "{v} vs {exact}");
}
