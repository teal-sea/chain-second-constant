#!/usr/bin/env python3
"""Check study manifests, replay every script, then re-inventory the tree.

A manifest line is exactly "<64 lowercase hex>  <relative path>": two spaces, no
asterisk marker, and the path is canonical relative POSIX (no ./, no backslash,
no empty, . or .. component). Each study must list every file beneath it once,
no symlink may appear at any depth, the studies folder may hold only the eleven
named studies, and every study must list its entry document (ROADMAP.md for
roadmap, README.md elsewhere). All hashes are compared before anything runs;
each script then runs with its own folder as working directory.
After the replay the whole tree is checked again with the same routines: files
added or removed, unexpected studies or loose files, new symlinks (reported,
never followed), and any change to the SHA256SUMS bytes are failures, as is
every listed file whose digest no longer matches the original manifest.
This is a reproduction check on a trusted checkout, not a sandbox.
"""
import hashlib, os, re, sys
from pathlib import Path
from subprocess import DEVNULL, TimeoutExpired, run

COUNTS = {"weak-mixing": 10, "normalization": 4, "ontologies": 4,
          "roadmap": 0, "two-routes": 3, "collective": 4,
          "dimensions": 4, "persistence": 5, "propagation": 4,
          "frontier": 3, "scale": 3}
DOCS = {"roadmap": "ROADMAP.md"}
STUDIES = Path(__file__).resolve().parent.parent / "studies"
ENV, TIMEOUT = {"PATH": "/usr/bin:/bin", "LC_ALL": "C.UTF-8"}, 300
LINE = re.compile(r"([0-9a-f]{64})  (\S.*)\Z")

def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def canonical(name):
    return (name == name.strip() and "\\" not in name and "//" not in name
            and not name.startswith(("*", "./")) and not name.endswith("/")
            and all(part not in ("", ".", "..") for part in name.split("/")))

def manifest(folder, errors, where):
    path = folder / "SHA256SUMS"
    if path.is_symlink() or not path.is_file():
        errors.append(f"{where}: missing SHA256SUMS")
        return {}
    entries = {}
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        match = LINE.fullmatch(line)
        if not match:
            errors.append(f"{where}: bad line {number}")
            continue
        claimed, name = match.groups()
        if name.startswith("/") or ".." in name.split("/"):
            errors.append(f"{where}: escape {name}")
        elif not canonical(name):
            errors.append(f"{where}: noncanonical {name}")
        elif name in entries:
            errors.append(f"{where}: duplicate {name}")
        else:
            entries[name] = claimed
    return entries

def tree(folder, errors, where):
    """Return relative file paths, reporting symlinks without following them."""
    files, pending = [], [("", folder)]
    while pending:
        prefix, current = pending.pop()
        with os.scandir(current) as scan:
            for item in scan:
                rel = f"{prefix}/{item.name}" if prefix else item.name
                if item.is_symlink():
                    errors.append(f"{where}: symlink {rel}")
                elif item.is_dir(follow_symlinks=False):
                    pending.append((rel, Path(item.path)))
                elif item.is_file(follow_symlinks=False):
                    files.append(rel)
    return sorted(files)

def inventory(folder):
    path = folder / "SHA256SUMS"
    if path.is_symlink() or not path.is_file():
        return None
    return path.read_bytes()

def check(errors):
    empty = {"top": {}, "studies": {}}
    if STUDIES.is_symlink() or not STUDIES.is_dir():
        errors.append("studies: missing or symlinked")
        return [], empty
    top = {}
    for item in sorted(STUDIES.iterdir()):
        if item.name in COUNTS:
            top[item.name] = "study"
        elif item.is_symlink():
            top[item.name] = "symlink"
            errors.append(f"studies: unexpected symlink {item.name}")
        elif item.is_dir():
            top[item.name] = "study"
            errors.append(f"studies: unexpected study {item.name}")
        else:
            top[item.name] = "file"
            errors.append(f"studies: unexpected file {item.name}")
    plan, found = [], {}
    for study, count in COUNTS.items():
        folder = STUDIES / study
        if folder.is_symlink() or not folder.is_dir():
            errors.append(f"{study}: missing study directory")
            continue
        entries = manifest(folder, errors, study)
        actual = [rel for rel in tree(folder, errors, study) if rel != "SHA256SUMS"]
        need = DOCS.get(study, "README.md")
        if need not in entries:
            errors.append(f"{study}: missing {need} from manifest")
        errors += [f"{study}: missing {rel}" for rel in sorted(set(entries) - set(actual))]
        errors += [f"{study}: unlisted {rel}" for rel in sorted(set(actual) - set(entries))]
        scripts = sorted(rel for rel in actual if rel.endswith(".py"))
        if len(scripts) != count:
            errors.append(f"{study}: {len(scripts)} scripts, expected {count}")
        for rel in sorted(set(actual) & set(entries)):
            if digest(folder / rel) != entries[rel]:
                errors.append(f"{study}: hash mismatch {rel}")
        plan += [(folder, rel) for rel in scripts]
        found[study] = (folder, entries, actual, inventory(folder))
    return plan, {"top": top, "studies": found}

def changed(path, claimed):
    try:
        return path.is_symlink() or not path.is_file() or digest(path) != claimed
    except OSError:
        return True

def audit(before, errors):
    """Re-run check() and report every difference from the pre-run snapshot."""
    _, after = check(errors)
    for study in sorted(set(after["studies"]) - set(before["studies"])):
        errors.append(f"{study}: study appeared after replay")
    for study in sorted(set(before["studies"]) - set(after["studies"])):
        errors.append(f"{study}: study vanished after replay")
    for study in sorted(set(before["studies"]) & set(after["studies"])):
        folder, entries, files, sums = before["studies"][study]
        _, _, now_files, now_sums = after["studies"][study]
        errors += [f"{study}: added {rel}" for rel in sorted(set(now_files) - set(files))]
        errors += [f"{study}: removed {rel}" for rel in sorted(set(files) - set(now_files))]
        for rel in sorted(set(now_files) & set(entries)):
            if changed(folder / rel, entries[rel]):
                errors.append(f"{study}: mutated {rel}")
        if now_sums != sums:
            errors.append(f"{study}: mutated SHA256SUMS")

def replay(plan):
    failures = 0
    for folder, rel in plan:
        script = folder / rel
        try:
            proc = run([sys.executable, "-I", "-B", str(script)], cwd=script.parent,
                       env=ENV, timeout=TIMEOUT, stdin=DEVNULL, capture_output=True)
        except (OSError, TimeoutExpired) as exc:
            failures += 1
            print(f"FAIL {folder.name}/{rel}: {type(exc).__name__}")
            continue
        if proc.returncode:
            failures += 1
            last = proc.stderr.decode("utf-8", "replace").strip().splitlines()
            print(f"FAIL {folder.name}/{rel}: exit {proc.returncode}"
                  f" {last[-1][:120] if last else ''}")
    return failures

def main():
    errors = []
    plan, before = check(errors)
    for error in errors:
        print(f"FAIL {error}")
    if errors:
        print(f"hashes: {len(errors)} problem(s); no scripts run")
        return 1
    print("hashes: all eleven manifests exact")
    failures = replay(plan)
    after = []
    audit(before, after)
    for error in after:
        print(f"FAIL {error}")
    print(f"scripts: {len(plan) - failures}/{len(plan)} passed")
    return 1 if failures or after else 0

if __name__ == "__main__":
    sys.exit(main())
