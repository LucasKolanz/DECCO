"""Exercise the converter executable with each enabled storage backend."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

binary = Path(sys.argv[1]).resolve()
formats = ["csv", "h5"] if sys.argv[2] == "1" else ["csv"]


def convert(source, dest, schema, fmt, *args, fail=False):
    result = subprocess.run([binary, source, dest, schema, fmt, *args],
                            capture_output=True, text=True)
    if fail:
        assert result.returncode > 0, result
        assert not Path(str(dest) + ".converting").exists()
    elif result.returncode:
        raise AssertionError(result.stderr)
    suffix = "data.h5" if fmt == "h5" else ("trajectory.csv" if schema == "v2" else "simData.csv")
    return dest / ("1_RELAX" + suffix)


def rows(path):
    with path.open() as stream:
        return list(csv.reader(stream))[1:]


with TemporaryDirectory() as tmp:
    root = Path(tmp)
    source = root / "1_RELAXsimData.csv"
    source.write_text("x0,y0,z0,wx0,wy0,wz0,wmag0,vx0,vy0,vz0,bound0\n"
                      "1,2,3,0,3,4,5,6,7,8,0\n2,3,4,0,3,4,5,6,7,8,0\n")
    original = source.read_bytes()
    (root / "1_RELAXconstants.csv").write_text("1,2,3\n")
    clock = root / "clock.csv"
    clock.write_text("step,time\n9,0\n12,0.25\n")
    dest = root / "result"
    convert(source, dest, "v2", "csv", "--skip", "2", fail=True)
    assert not dest.exists()
    bare = convert(source, dest, "v2", "csv", "--timeline", clock)
    assert not rows(dest / "1_RELAXenergy.csv")
    convert(bare, root / "bare", "legacy", "csv")
    assert not (root / "bare/1_RELAXenergy.csv").exists()
    energy = root / "1_RELAXenergy.csv"
    energy.write_text("Time,PE,KE,E,p,L\n0,1,2,3,4,5\n0.25,2,3,5,6,7\n")
    for args in [(), ("--skip", "0"), ("--skip", "-1")]:
        convert(source, root / "bad", "v2", "csv", *args, fail=True)
    for tail in ["", "9,0.25\n", "12,0.5\n", "12,0.25\n13,1\n"]:
        bad = root / "bad.csv"
        bad.write_text("step,time\n9,0\n" + tail)
        convert(source, root / "bad", "v2", "csv", "--timeline", bad, fail=True)
        assert not (root / "bad").exists()
    regular = convert(source, root / "regular", "v2", "csv", "--skip", "10")
    assert [r[0] for r in rows(regular)] == ["0", "10"]
    convert(source, dest, "v2", "csv", "--skip", "10", fail=True)
    assert rows(bare)[0][0] == "9"
    for fmt in formats:
        legacy = convert(source, root / ("legacy_" + fmt), "legacy", fmt)
        modern = convert(legacy, root / ("modern_" + fmt), "v2", fmt, "--timeline", clock)
        copy = convert(modern, root / ("copy_" + fmt), "v2", "csv")
        assert rows(copy) == [
            "9,0,0,0,1,2,3,6,7,8,0,3,4".split(","),
            "12,0.25,0,0,2,3,4,6,7,8,0,3,4".split(",")]
        assert rows(copy.parent / "1_RELAXparticles.csv") == [["0","1","2","3"]]
        back = convert(copy, root / ("back_" + fmt), "legacy", fmt)
        table = back.parent / "1_RELAXtimeline.csv"
        assert rows(table) == rows(clock)
        again = convert(back, root / ("again_" + fmt), "v2", "csv", "--timeline", table)
        assert rows(again) == rows(copy)
        assert [r[1:] for r in rows(again.parent / "1_RELAXenergy.csv")] == rows(energy)
    if "h5" not in formats:
        convert(source, root / "disabled", "v2", "h5", "--skip", "10", fail=True)
    assert source.read_bytes() == original
