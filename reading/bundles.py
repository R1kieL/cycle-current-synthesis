"""Make the full release and three self-contained topic downloads.

Run in a clean copy with the versioned SHA256SUMS intact. Only manifest
members are eligible. No Git checkout, network or third-party package needed.
"""

import argparse
from hashlib import sha256
from pathlib import Path, PurePosixPath
import posixpath
import re
import sys
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "fixed"))
from studies import TOPICS

FIGURES = {
    "size": {"ladder", "shift", "speed", "cap"},
    "topology": {"graphs", "price", "meeting", "double"},
    "time": {"duration", "passages", "rare"},
}
BASE = {
    "LICENSE",
    "CITATION.cff",
    "CITATION.bib",
    "reading/demo.py",
    "budget.py",
    "cycle.py",
    "example.py",
    "generator.py",
    "graphics.py",
    "realize.py",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def manifest(items):
    return "".join(
        sha256(data).hexdigest() + "  " + key + "\n" for key, data in sorted(items.items())
    ).encode()


def snapshot():
    files = {}
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, key = line.split("  ", 1)
        path = ROOT / key
        require(
            re.fullmatch(r"[A-Za-z0-9_./-]+", key)
            and not key.startswith("/")
            and not set(key.split("/")) & {"", ".", "..", ".git", "tmp", "references"}
            and key not in files
            and key != "SHA256SUMS"
            and path.resolve().is_relative_to(ROOT)
            and not path.is_symlink(),
            f"Unsafe or repeated path {key}",
        )
        data = path.read_bytes()
        require(sha256(data).hexdigest() == digest, f"Changed file {key}")
        files[key] = data
    require(manifest(files) == (ROOT / "SHA256SUMS").read_bytes(), "Noncanonical manifest")
    return files


def local_link(parent, name):
    return posixpath.normpath(posixpath.join(parent, name))


def topic_files(files, topic):
    """Keep shared Python imports intact. Only the selected papers are included."""
    stem = TOPICS[topic]
    readme = f"reading/{topic}.md"
    paths = BASE | {
        readme,
        "fixed/requirements.txt",
        "fixed/paper/style.tex",
        f"fixed/paper/{stem}.tex",
        f"fixed/output/pdf/{stem}.pdf",
    }
    paths.update(f"fixed/paper/figures/{name}.pdf" for name in FIGURES[topic])
    # The integrated verifier and inverse solver import across studies.
    # Retain the small supporting tables and rational certificates with them.
    paths.update(
        k
        for k in files
        if k.startswith(("fixed/data/", "fixed/certificates/"))
        or (k.startswith("fixed/") and k.endswith(".py"))
    )
    if topic == "size":
        paths.update({"requirements.txt", "reading/synthesis.md"})
        paths.update(
            k
            for k in files
            if k.startswith(("minimum/", "paper/", "output/pdf/"))
            or ("/" not in k and k.endswith(".py"))
        )
    if topic == "time":
        paths.add("fixed/REVIEW.md")
    if topic == "topology":
        paths.add("reading/networks.png")
    subset = {k: files[k] for k in paths}
    subset["fixed/STUDY"] = (topic + "\n").encode()
    # The cross-topic guide lives only in the full tree. Keep topic ZIPs small.
    subset[readme] = subset[readme].replace(
        b"](output/pdf/guide.pdf)",
        b"](https://github.com/R1kieL/cycle-current-synthesis/blob/v0.3.2/reading/output/pdf/guide.pdf)",
    )

    def move(match):
        name = match[1]
        if name.startswith(("https://", "#")):
            return match[0]
        return "](" + local_link("reading", name) + ")"

    subset["README.md"] = re.sub(r"\]\(([^)]+)\)", move, subset[readme].decode()).encode()
    return subset


def validate_links(files):
    for key, data in files.items():
        if not key.endswith(".md"):
            continue
        for ref in re.findall(r"\]\(([^)]+)\)", data.decode()):
            if ref.startswith(("https://", "#")):
                continue
            name = local_link(posixpath.dirname(key), ref.split("#")[0])
            require(
                name in files or any(k.startswith(name + "/") for k in files),
                f"{key} has a missing link to {ref}",
            )


def archive(out, name, contents):
    files = {**contents, "SHA256SUMS": manifest(contents)}
    validate_links(files)
    target = out / (name + ".zip")
    with ZipFile(target, "w", compression=ZIP_DEFLATED, compresslevel=9) as z:
        for path, content in sorted(files.items()):
            info = ZipInfo(f"{name}/{path}", (2027, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, content, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(target) as z:
        require(z.testzip() is None and len(z.namelist()) == len(files), "Bad ZIP")
        require({k.split("/", 1)[1]: z.read(k) for k in z.namelist()} == files, "Archive changed")
    print(target.name, len(files), "files,", sum(k.endswith(".pdf") for k in files), "PDFs")
    return target


def check_demos(out):
    """Exercise each freshly packed subset without the rest of the checkout."""
    for topic in TOPICS:
        with TemporaryDirectory() as temp, ZipFile(out / (topic + ".zip")) as archive:
            archive.extractall(temp)
            work = Path(temp) / topic
            expected = 3 if topic == "size" else 1
            papers = list(work.glob("**/output/pdf/*.pdf"))
            require(len(papers) == expected, f"Wrong paper count in {topic}")
            subprocess.run(
                [sys.executable, "-I", "-S", "-B", "reading/demo.py", topic], cwd=work, check=True
            )
            print(topic, "standalone demo passed")


def build(out):
    files = snapshot()
    out = out.resolve()
    require(
        not (out / "SHA256SUMS").resolve() == (ROOT / "SHA256SUMS").resolve(),
        "Choose an output directory separate from the repository root",
    )
    out.mkdir(parents=True, exist_ok=True)
    targets = [archive(out, "cycle-current-synthesis", files)]
    for topic in TOPICS:
        targets.append(archive(out, topic, topic_files(files, topic)))
    entries = {target.name: target.read_bytes() for target in targets}
    entries["guide.html"] = files["docs/index.html"]
    (out / "guide.html").write_bytes(entries["guide.html"])
    for key, data in files.items():
        if "output/pdf/" in key and key.endswith(".pdf"):
            name = PurePosixPath(key).name
            require(name not in entries and (out / name).resolve() != (ROOT / key).resolve(), name)
            (out / name).write_bytes(data)
            entries[name] = data
    (out / "SHA256SUMS").write_bytes(manifest(entries))
    print("Release assets and SHA256SUMS in", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "tmp/bundles")
    parser.add_argument(
        "--check-demos", action="store_true", help="test all three packaged examples"
    )
    args = parser.parse_args()
    build(args.out)
    if args.check_demos:
        check_demos(args.out)
