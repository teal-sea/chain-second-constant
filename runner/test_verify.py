"""End-to-end tests for verify.py against a synthetic eleven-study checkout."""
import hashlib, subprocess, sys, tempfile, unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
COUNTS = {"weak-mixing": 10, "normalization": 4, "ontologies": 4,
          "roadmap": 0, "two-routes": 3, "collective": 4,
          "dimensions": 4, "persistence": 5, "propagation": 4,
          "frontier": 3, "scale": 3}
TOTAL = sum(COUNTS.values())
DOCS = {"roadmap": "ROADMAP.md"}

def write_sums(folder):
    rows = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(folder).as_posix()}\n"
            for p in sorted(folder.rglob("*"))
            if p.is_file() and not p.is_symlink() and p.name != "SHA256SUMS"]
    (folder / "SHA256SUMS").write_text("".join(rows))

class VerifyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        runner = self.root / "runner"
        runner.mkdir()
        (runner / "verify.py").write_bytes((HERE / "verify.py").read_bytes())
        studies = self.root / "studies"
        studies.mkdir()
        for study, count in COUNTS.items():
            folder = studies / study
            folder.mkdir()
            (folder / DOCS.get(study, "README.md")).write_text(study + "\n")
            for index in range(count):
                sub = folder / "first-stage" if index >= 8 and study == "weak-mixing" else folder
                sub.mkdir(exist_ok=True)
                (sub / f"s{index}.py").write_text("pass\n")
            if study == "weak-mixing":
                (folder / "notes.txt").write_text("0\n")
            write_sums(folder)

    def tearDown(self):
        self.tmp.cleanup()

    def verify(self):
        p = subprocess.run([sys.executable, "-I", "-B", str(self.root / "runner/verify.py")],
                           capture_output=True, text=True, timeout=120)
        return p.returncode, p.stdout + p.stderr

    def test_clean(self):
        code, out = self.verify()
        self.assertEqual(code, 0, out)
        self.assertIn("hashes: all eleven manifests exact", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_tampered_hash(self):
        (self.root / "studies/collective/s0.py").write_text("raise SystemExit(1)\n")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("collective: hash mismatch s0.py", out)
        self.assertNotIn("scripts:", out)

    def test_missing_and_extra(self):
        (self.root / "studies/roadmap/ROADMAP.md").unlink()
        (self.root / "studies/persistence/extra.txt").write_text("x")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("missing ROADMAP.md", out)
        self.assertIn("unlisted extra.txt", out)

    def test_symlink(self):
        folder = self.root / "studies/ontologies"
        (folder / "s0.py").unlink()
        (folder / "s0.py").symlink_to(folder / "s1.py")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("symlink s0.py", out)

    def test_duplicate_and_escape(self):
        folder = self.root / "studies/two-routes"
        lines = (folder / "SHA256SUMS").read_text().splitlines(keepends=True)
        (folder / "SHA256SUMS").write_text("".join(lines) + lines[0])
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("duplicate README.md", out)
        (folder / "SHA256SUMS").write_text("0" * 64 + "  ../outside.py\n")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("escape ../outside.py", out)

    def test_failing_script(self):
        folder = self.root / "studies/dimensions"
        (folder / "s0.py").write_text("raise SystemExit(7)\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn(f"scripts: {TOTAL - 1}/{TOTAL} passed", out)
        self.assertIn("FAIL dimensions/s0.py: exit 7", out)

    def test_count_enforced(self):
        folder = self.root / "studies/roadmap"
        (folder / "late.py").write_text("pass\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("roadmap: 1 scripts, expected 0", out)

    def test_unexpected_top_level_entries(self):
        (self.root / "studies/extra").mkdir()
        (self.root / "studies/loose.txt").write_text("x")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("unexpected study extra", out)
        self.assertIn("unexpected file loose.txt", out)
        self.assertNotIn("scripts:", out)

    def test_empty_manifest_needs_entry_document(self):
        (self.root / "studies/roadmap/ROADMAP.md").unlink()
        (self.root / "studies/roadmap/SHA256SUMS").write_text("")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("roadmap: missing ROADMAP.md", out)
        (self.root / "studies/collective/SHA256SUMS").write_text("")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("collective: missing README.md", out)

    def test_single_space_separator_rejected(self):
        folder = self.root / "studies/two-routes"
        rows = (folder / "SHA256SUMS").read_text().splitlines()
        (folder / "SHA256SUMS").write_text(
            "".join(row.replace("  ", " ", 1) + "\n" for row in rows))
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("two-routes: bad line 1", out)
        self.assertNotIn("scripts:", out)

    def test_noncanonical_paths_rejected(self):
        folder = self.root / "studies/collective"
        backslash = chr(92)
        (folder / "SHA256SUMS").write_text(
            (folder / "SHA256SUMS").read_text()
            + "0" * 64 + "  ./s0.py\n"
            + "0" * 64 + "  sub" + backslash + "s0.py\n")
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("noncanonical ./s0.py", out)
        self.assertIn("noncanonical sub" + backslash + "s0.py", out)

    def test_nested_symlinks(self):
        folder = self.root / "studies/weak-mixing"
        nested = folder / "first-stage/s8.py"
        nested.unlink()
        nested.symlink_to(folder / "s0.py")
        (folder / "linked").symlink_to(folder / "first-stage", target_is_directory=True)
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("symlink first-stage/s8.py", out)
        self.assertIn("symlink linked", out)

    def test_script_runs_in_its_own_directory(self):
        folder = self.root / "studies/weak-mixing"
        (folder / "first-stage/data.txt").write_text("ok\n")
        (folder / "first-stage/s8.py").write_text(
            "import pathlib\np = pathlib.Path('data.txt')\n"
            "assert p.is_file() and p.read_text().strip() == 'ok'\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 0, out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_replay_mutation_detected(self):
        folder = self.root / "studies/weak-mixing"
        (folder / "s0.py").write_text(
            "import pathlib\npathlib.Path('notes.txt').write_text('changed')\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertIn("FAIL weak-mixing: mutated notes.txt", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_post_run_unlisted_file_detected(self):
        folder = self.root / "studies/weak-mixing"
        (folder / "s0.py").write_text(
            "import pathlib\npathlib.Path('polluted.txt').write_text('x')\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("unlisted polluted.txt", out)
        self.assertIn("added polluted.txt", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_post_run_blanked_manifest_detected(self):
        folder = self.root / "studies/persistence"
        (folder / "s0.py").write_text(
            "import pathlib\npathlib.Path('SHA256SUMS').write_text('')\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("mutated SHA256SUMS", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_post_run_rehashed_manifest_detected(self):
        folder = self.root / "studies/collective"
        (folder / "s0.py").write_text(
            "import hashlib, pathlib\n"
            "target = pathlib.Path('README.md')\n"
            "target.write_text('changed')\n"
            "rows = []\n"
            "for p in sorted(pathlib.Path('.').rglob('*')):\n"
            "    if p.is_file() and p.name != 'SHA256SUMS':\n"
            "        digest = hashlib.sha256(p.read_bytes()).hexdigest()\n"
            "        rows.append(digest + '  ' + p.as_posix() + chr(10))\n"
            "pathlib.Path('SHA256SUMS').write_text(''.join(rows))\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("mutated README.md", out)
        self.assertIn("mutated SHA256SUMS", out)

    def test_post_run_removed_file_detected(self):
        folder = self.root / "studies/weak-mixing"
        (folder / "s0.py").write_text(
            "import pathlib\npathlib.Path('notes.txt').unlink()\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("removed notes.txt", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_post_run_unexpected_study_detected(self):
        folder = self.root / "studies/dimensions"
        (folder / "s0.py").write_text(
            "import pathlib\nlate = pathlib.Path('../late')\nlate.mkdir()\n"
            "(late / 'x.txt').write_text('x')\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("unexpected study late", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_post_run_symlink_not_followed(self):
        folder = self.root / "studies/ontologies"
        (folder / "s0.py").write_text(
            "import pathlib\npathlib.Path('notes.txt').symlink_to('/etc/passwd')\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("symlink notes.txt", out)
        self.assertIn(f"scripts: {TOTAL}/{TOTAL} passed", out)

    def test_post_run_nested_manifest_detected(self):
        folder = self.root / "studies/weak-mixing"
        (folder / "s0.py").write_text(
            "import pathlib\npathlib.Path('first-stage/SHA256SUMS').write_text('')\n")
        write_sums(folder)
        code, out = self.verify()
        self.assertEqual(code, 1, out)
        self.assertIn("unlisted first-stage/SHA256SUMS", out)
        self.assertIn("added first-stage/SHA256SUMS", out)

if __name__ == "__main__":
    unittest.main()
