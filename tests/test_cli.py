#!/usr/bin/env python3
"""Regression tests of the massccs program: test_cli.py <massccs> <group>

groups: examples formats invalid options iterations reference threads
"""
import glob
import json
import math
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C60 = os.path.join(ROOT, "inputs", "molecules", "c60.xyz")
UBQ = os.path.join(ROOT, "inputs", "molecules", "04_1ubq_charge_4e_min")
failures = 0


def check(ok, name):
    global failures
    failures += not ok
    print("ok  " if ok else "FAIL", name, flush=True)


def run(**options):
    """returns (exit code, output, CCS, error, lost %)"""
    config = {"targetFileName": C60, "numberProbe": 1000, "nIter": 2, "seed": 2104, "nthreads": 2,
              "GasBuffer": "He", "Long-range forces": "yes", "polarizability": "yes"}
    config.update({k.replace("_", " "): v for k, v in options.items()})
    config = {k: v for k, v in config.items() if v is not None}
    with open("input.json", "w") as f:
        json.dump(config, f)
    return execute("input.json")


def execute(*args, cwd=None):
    p = subprocess.run([PROGRAM, *args], cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=300)

    def value(pattern):
        found = re.search(pattern, p.stdout)
        return float(found.group(1)) if found else math.nan

    return (p.returncode, p.stdout, value(r"average value of CCS = (\S+)"), value(r"error value of CCS = (\S+)"),
            value(r"lost trajectories: \d+ \((\S+) %"))


def write(name, text):
    with open(name, "w") as f:
        f.write(text)
    return name


def atoms():
    with open(C60) as f:
        return [line.split() for line in f.read().splitlines()[2:62]]


def pqr(chain="", name="C", residue="C60", record="ATOM"):
    return "".join(f"{record} {i + 1} {name} {residue} {chain} 1 {a[1]} {a[2]} {a[3]} {a[4]} 1.7\n"
                   for i, a in enumerate(atoms()))


def mfj(scale=1.0, units="ang", charges="calc"):
    rows = "".join(f"{float(a[1]) / scale:.12g} {float(a[2]) / scale:.12g} {float(a[3]) / scale:.12g} 12 {a[4]}\n"
                   for a in atoms())
    return f"c60\n1\n60\n{units}\n{charges}\n{scale}\n{rows}"


def examples():
    """the files of inputs/configs run from the root of the repository, and every force field can be read"""
    configs = sorted(glob.glob(os.path.join(ROOT, "inputs", "configs", "*.json")))
    fields = sorted(glob.glob(os.path.join(ROOT, "inputs", "force_fields", "*.ff")))
    check(configs and fields, "example files found")
    for path in configs:
        with open(path) as f:
            config = json.load(f)
        config.update({"numberProbe": 500, "nIter": 2, "nthreads": 2})
        name = os.path.abspath(write("example.json", json.dumps(config)))
        code, _, ccs, _, _ = execute(name, cwd=ROOT)
        check(code == 0 and ccs > 0, os.path.basename(path))
    for path in fields:
        code, _, ccs, _, _ = run(**{"force-field": path, "numberProbe": 200})
        check(code == 0 and ccs > 0, os.path.basename(path))


def formats():
    """the same molecule in every format gives the same CCS and charge"""
    reference = run(GasBuffer="N2")
    charge = re.search(r"charge state: (\S+)", reference[1]).group(1)
    check(reference[0] == 0 and reference[2] > 0, "c60 xyz")
    files = {"c60.pqr": pqr(), "chain.pqr": pqr(chain="A"), "c60.mfj": mfj(), "scaled.mfj": mfj(scale=0.5),
             "blank.xyz": open(C60).read() + "\n\n"}
    for name, text in files.items():
        code, out, ccs, _, _ = run(GasBuffer="N2", targetFileName=write(name, text))
        check(code == 0 and abs(ccs / reference[2] - 1) < 0.02 and f"charge state: {charge} " in out, name)
    a, b = (run(targetFileName=UBQ + e, numberProbe=200) for e in (".pqr", ".xyz"))
    check(a[0] == 0 and a[2] == b[2], "ubiquitin pqr and xyz")
    # CA of an amino acid is carbon
    code, _, ccs, _, _ = run(GasBuffer="N2", targetFileName=write("ca.pqr", pqr(name="CA", residue="ALA")))
    check(code == 0 and abs(ccs / reference[2] - 1) < 0.02, "CA atom of a residue is carbon")
    code, out, *_ = run(targetFileName=write("het.pqr", pqr() + pqr(record="HETATM")))
    check(code == 0 and "60 HETATM records were ignored" in out, "HETATM warning")
    code, _, ccs, _, _ = run(GasBuffer="N2", targetFileName=write("one.xyz", "1\nc\nC 0 0 0 1\n"))
    check(code == 0 and ccs > 0, "single atom")


def invalid():
    """invalid data finishes with an error message and a non-zero code"""
    rows = [" ".join(a) for a in atoms()]

    def xyz(lines):
        return "60\nc\n" + "\n".join(lines) + "\n"

    files = {
        "columns3.xyz": xyz(r.rsplit(" ", 2)[0] for r in rows), "columns6.xyz": xyz(r + " 1" for r in rows),
        "short.xyz": xyz(rows[:-1]), "long.xyz": xyz(rows + rows[:1]), "text.xyz": xyz(["C a b c 0"] + rows[1:]),
        "nan.xyz": xyz(["C nan 0 0 0"] + rows[1:]), "empty.xyz": "", "empty.pqr": "", "columns.pqr": "ATOM 1 C C60 1 0 0\n",
        "chlorine.pqr": pqr(name="CL1"), "sodium.pqr": pqr(name="NA", residue="NA"),
        "units.mfj": mfj(units="au"), "charges.mfj": mfj(charges="other"), "short.mfj": mfj()[:-60], "c60.pdb": "",
    }
    cases = {name: {"targetFileName": write(name, text)} for name, text in files.items()}
    cases.update({f"missing file {e}": {"targetFileName": "missing" + e} for e in (".pqr", ".xyz", ".mfj")})
    cases.update({
        "no target": {"targetFileName": None}, "missing force field": {"force-field": "missing.ff"},
        "gas": {"GasBuffer": "Xe"}, "yes or no": {"polarizability": "maybe"}, "dt": {"dt": -1.0},
        "dt text": {"dt": "10"}, "numberProbe": {"numberProbe": 0}, "nthreads": {"nthreads": 0},
    })
    for name, options in cases.items():
        code, out, *_ = run(**options)
        check(code == 1 and "ERROR: " in out, f"invalid {name}")
    # a huge word of a damaged file is not repeated in full
    for name, line in (("number", "C " + "x" * 100000 + " 0 0 0"), ("type", "x" * 100000 + " 0 0 0 0")):
        code, out, *_ = run(targetFileName=write("huge.xyz", xyz([line] + rows[1:])))
        check(code == 1 and "ERROR: " in out and "x" * 50 + "..." in out and len(out) < 10000, f"huge {name}")
    check(execute("missing.json")[0] == 1, "missing json")
    check(execute(write("bad.json", "{"))[0] == 1, "invalid json")
    check(execute()[0] == 1, "no arguments")


def options():
    """every combination of the options gives a finite CCS without lost trajectories"""
    for gas in ("He", "Ar", "co2", "N2", "CO2"):
        for n in range(16):
            short, long, forces, induced = ("yes" if n & bit else "no" for bit in (1, 2, 4, 8))
            code, out, ccs, error, lost = run(**{
                "GasBuffer": gas, "numberProbe": 250, "Short-range cutoff": short, "Long-range cutoff": long,
                "Long-range forces": forces, "polarizability": induced})
            applied = re.search(r"Interactions applied.*", out).group(0)
            shown = (("coulomb" in applied) == (forces == "yes" and gas in ("N2", "CO2"))
                     and ("induced" in applied) == (induced == "yes"))
            check(code == 0 and math.isfinite(ccs) and ccs > 0 and error > 0 and lost <= 0.1 and shown,
                  f"{gas:3s} cutoffs {short}/{long} long-range {forces} polarizability {induced}: {ccs:.1f} +- {error:.1f}")
        code, _, ccs, _, lost = run(GasBuffer=gas, Equipotential="yes", numberProbe=500)
        check(code == 0 and ccs > 0 and lost <= 0.1, f"{gas} equipotential")


def iterations():
    """only the first 100 iterations are printed, and the results use all of them"""
    for n, printed, note in ((100, 100, False), (101, 100, True), (2000, 100, True)):
        code, out, ccs, _, _ = run(numberProbe=20, nIter=n)
        omegas = [float(x) for x in re.findall(r"^omega: (\S+)", out, re.M)]
        check(code == 0 and len(omegas) == printed and ("iterations were printed" in out) == note, f"{n} iterations printed")
        if n == 100:
            check(abs(sum(omegas) / n / ccs - 1) < 1e-4, "average of the printed iterations")
    whole = run(numberProbe=40000, nIter=1)[2]
    check(abs(ccs / whole - 1) < 1e-4, f"the average uses all the iterations: {ccs} {whole}")


def reference():
    """C60 in N2 against HPCCS (same Lennard-Jones parameters): 213.5 +- 3.8 Ang^2"""
    code, _, ccs, error, lost = run(GasBuffer="N2", numberProbe=5000, nIter=4)
    check(code == 0 and lost <= 0.1 and abs(ccs - 213.5) < 3 * math.hypot(error, 3.8),
          f"HPCCS reference: {ccs} +- {error}")
    # without the limit of the angle CO2 is well above the old biased value (207)
    code, _, ccs, error, lost = run(GasBuffer="CO2", numberProbe=5000)
    check(code == 0 and lost <= 0.1 and abs(ccs - 283.0) < 3 * math.hypot(error, 5.9), f"CO2: {ccs} +- {error}")


def threads():
    """the result does not depend on the number of threads and changes with the seed"""
    results = [run(GasBuffer="N2", nthreads=n)[2:4] for n in (1, 2, 3)]
    check(results[0] == results[1] == results[2], f"threads: {results}")
    check(run(GasBuffer="N2", seed=1)[2] != results[0][0], "seed")


if __name__ == "__main__":
    PROGRAM = os.path.abspath(sys.argv[1])
    with tempfile.TemporaryDirectory() as directory:
        os.chdir(directory)
        globals()[sys.argv[2]]()
        os.chdir(ROOT)
    print(failures, "failures")
    sys.exit(1 if failures else 0)
