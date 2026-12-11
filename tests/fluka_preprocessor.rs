//! Port of pyg4ometry's `tests/fluka/test_FlukaPreprocessor.py`.

mod common;
use common::*;
use rsg4ometry::fluka;
use std::path::PathBuf;

/// `textwrap.dedent` of a `"""\` string: no leading newline, no
/// trailing indentation line.
fn dedent(text: &str) -> String {
    let text = text.strip_prefix('\n').unwrap_or(text).trim_end_matches(' ');
    let indent = text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.len() - l.trim_start().len()).min().unwrap_or(0);
    text.lines().map(|l| if l.len() >= indent { &l[indent..] } else { l.trim_start() }).collect::<Vec<_>>().join("\n") + "\n"
}

fn write(dir: &PathBuf, text: &str, name: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, dedent(text)).unwrap();
    p
}

fn lines_in(dir: &PathBuf, text: &str, defines: &[(&str, Option<&str>)]) -> rsg4ometry::Result<Vec<String>> {
    fluka::preprocess_file(write(dir, text, "input.inp"), defines)
}

fn lines(test: &str, text: &str, defines: &[(&str, Option<&str>)]) -> Vec<String> {
    lines_in(&tmpdir(test), text, defines).unwrap()
}

fn flags<'a>(names: &[&'a str]) -> Vec<(&'a str, Option<&'a str>)> {
    names.iter().map(|n| (*n, None)).collect()
}

const IF_ELIF_ELSE: &str = "
    #if box
    BOX_LINE
    #elif sphere
    SPHERE_LINE
    #else
    ELSE_LINE
    #endif
    ";

#[test]
fn preprocess_no_defines() {
    assert_eq!(lines("pp_none", IF_ELIF_ELSE, &[]), ["ELSE_LINE"]);
}

#[test]
fn preprocess_define_list() {
    assert_eq!(lines("pp_list1", IF_ELIF_ELSE, &flags(&["box"])), ["BOX_LINE"]);
    assert_eq!(lines("pp_list2", IF_ELIF_ELSE, &flags(&["sphere"])), ["SPHERE_LINE"]);
}

#[test]
fn preprocess_define_single_string() {
    assert_eq!(lines("pp_single", IF_ELIF_ELSE, &[("sphere", None)]), ["SPHERE_LINE"]);
}

#[test]
fn preprocess_define_first_branch_wins() {
    assert_eq!(lines("pp_first", IF_ELIF_ELSE, &flags(&["sphere", "box"])), ["BOX_LINE"]);
}

#[test]
fn preprocess_define_dict_values() {
    let text = "
    #if flag
    FLAG_LINE
    #endif
    #define derived width*2
    #if derived
    DERIVED_LINE
    #endif
    ";
    assert_eq!(lines("pp_dict", text, &[("flag", None), ("width", Some("1.5 + 1.5"))]), ["FLAG_LINE", "DERIVED_LINE"]);
}

#[test]
fn preprocess_file_undef_overrides_external() {
    let text = "
    #undef box
    #if box
    BOX_LINE
    #else
    ELSE_LINE
    #endif
    ";
    assert_eq!(lines("pp_undef", text, &flags(&["box"])), ["ELSE_LINE"]);
}

#[test]
fn preprocess_ifdef_ifndef() {
    let text = "
    #ifdef box
    IFDEF_LINE
    #endif
    #ifndef box
    IFNDEF_LINE
    #else
    IFNDEF_ELSE_LINE
    #endif
    ";
    assert_eq!(lines("pp_ifdef1", text, &[]), ["IFNDEF_LINE"]);
    assert_eq!(lines("pp_ifdef2", text, &flags(&["box"])), ["IFDEF_LINE", "IFNDEF_ELSE_LINE"]);
}

#[test]
fn preprocess_nested_with_defines() {
    let text = "
    #if outer
    #if inner
    BOTH
    #else
    OUTER_ONLY
    #endif
    #else
    #if inner
    INNER_ONLY
    #endif
    #endif
    ";
    assert_eq!(lines("pp_nest1", text, &flags(&["outer", "inner"])), ["BOTH"]);
    assert_eq!(lines("pp_nest2", text, &flags(&["outer"])), ["OUTER_ONLY"]);
    assert_eq!(lines("pp_nest3", text, &flags(&["inner"])), ["INNER_ONLY"]);
    assert!(lines("pp_nest4", text, &[]).is_empty());
}

#[test]
fn preprocess_defines_apply_to_includes() {
    let d = tmpdir("pp_include");
    write(&d, IF_ELIF_ELSE, "included.inp");
    assert_eq!(lines_in(&d, "#include included.inp\n", &flags(&["sphere"])).unwrap(), ["SPHERE_LINE"]);
}

#[test]
fn preprocess_if_zero_is_false() {
    assert!(lines("pp_zero", "#if 0\nDISABLED\n#endif\n", &[]).is_empty());
}

#[test]
fn preprocess_invalid_define_name() {
    // pyg4ometry also rejects a non-string name (not expressible here)
    for (k, bad) in ["", "two words"].into_iter().enumerate() {
        assert!(lines_in(&tmpdir(&format!("pp_bad{k}")), IF_ELIF_ELSE, &[(bad, None)]).is_err(), "{bad:?}");
    }
}

#[test]
fn preprocess_unmatched_conditional() {
    for (k, d) in ["#elif box", "#else", "#endif"].into_iter().enumerate() {
        assert!(lines_in(&tmpdir(&format!("pp_unmatched{k}")), &format!("{d}\n"), &[]).is_err(), "{d}");
    }
}

const GEOMETRY: &str = "
    TITLE
    preprocessor defines test
    GEOBEGIN                                                              COMBNAME
        0    0
    SPH blkbody    0.0 0.0 0.0 1000.0
    SPH void       0.0 0.0 0.0 100.0
    #if box
    RPP target     -10.0 10.0 -10.0 10.0 -10.0 10.0
    #else
    SPH target     0.0 0.0 0.0 10.0
    #endif
    END
    BLKHOLE      5 +blkbody -void
    VOID         5 +void -target
    TARGET       5 +target
    END
    GEOEND
    ASSIGNMA    BLCKHOLE   BLKHOLE
    ASSIGNMA      VACUUM      VOID
    ASSIGNMA      COPPER    TARGET
    STOP
    ";

#[test]
fn reader_defines() {
    let p = write(&tmpdir("pp_reader"), GEOMETRY, "input.inp");
    let default = fluka::read_file(&p).unwrap();
    assert_eq!(default.bodies["target"].body.type_name(), "SPH");
    let with_box = fluka::read_file_with_defines(&p, &[("box", None)]).unwrap();
    assert_eq!(with_box.bodies["target"].body.type_name(), "RPP");
}

fn words(l: &[String]) -> Vec<Vec<&str>> {
    l.iter().map(|x| x.split_whitespace().collect()).collect()
}

#[test]
fn preprocess_dollar_substitution() {
    let text = "
    #define L 1
    #define LmXC 715
    #define coil 8.2
    #define half coil/2
    #define flag
    XYP zu1    -$LmXC
    XYP zd1    $LmXC
    ZCC c1     $coil $coil $half
    RPP r1     -$L $L 0 $L 0 1
    RPP f1     $flag $missing $Lx
    ";
    let l = lines("pp_dollar", text, &[]);
    assert_eq!(
        words(&l),
        [
            vec!["XYP", "zu1", "-715"],
            vec!["XYP", "zd1", "715"],
            vec!["ZCC", "c1", "8.2", "8.2", "4.1"],
            vec!["RPP", "r1", "-1", "1", "0", "1", "0", "1"],
            vec!["RPP", "f1", "$flag", "$missing", "$Lx"],
        ]
    );
}

#[test]
fn preprocess_dollar_substitution_keeps_fixed_format_columns() {
    // values are right-aligned to where the $name token ended
    let text = "
    #define w -.235482
    #define n 2
    BEAM             1.0                         $w        $n              PROTON
    ";
    let original = dedent(text).lines().nth(2).unwrap().to_string();
    let l = lines("pp_columns", text, &[]);
    assert_eq!(l.len(), 1);
    let line = &l[0];
    assert_eq!(line.split_whitespace().collect::<Vec<_>>(), ["BEAM", "1.0", "-0.235482", "2", "PROTON"]);
    assert_eq!(line.find("-0.235482").unwrap() + 9, original.find("$w").unwrap() + 2);
    assert_eq!(line.find(" 2 ").unwrap() + 2, original.find("$n").unwrap() + 2);
    assert_eq!(line.find("PROTON"), original.find("PROTON"));
}

#[test]
fn preprocess_dollar_substitution_keeps_a_separator() {
    let l = lines("pp_sep", "#define c 12.5\nZCC x $c $c 1\n", &[]);
    assert_eq!(l[0].split_whitespace().collect::<Vec<_>>(), ["ZCC", "x", "12.5", "12.5", "1"]);
}

#[test]
fn preprocess_dollar_substitution_external_defines() {
    let text = "XYP z1    $zpos\n";
    let l = lines("pp_ext1", text, &[("zpos", Some("Sqrt(4) * 10"))]);
    assert_eq!(l[0].split_whitespace().collect::<Vec<_>>(), ["XYP", "z1", "20.0"]);
    let l = lines("pp_ext2", text, &[("zpos", Some("3"))]);
    assert_eq!(l[0].split_whitespace().collect::<Vec<_>>(), ["XYP", "z1", "3"]);
}
