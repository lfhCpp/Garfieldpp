#!/usr/bin/env python3
"""Look for inherited methods that a derived class makes unreachable.

A class that declares a method with the same name as one of its base class
hides all the base-class overloads of that name unless it says
"using Base::name". Callers holding the derived type then cannot reach the
inherited ones -- and, because the call simply fails to compile, the loss is
usually noticed by a user rather than by the author. This has happened twice
in this library (MediumMagboltz::GetPenningTransfer,
ComponentCST::GetPotential), which is why the check is run rather than
remembered.

Run over the public headers; prints what it finds and returns 1 if anything
is left unexplained. Deliberate cases are listed in ALLOWED below, with the
reason.

Not checked here: an overload taking a bool by value swallowing a pointer
argument (a pointer converts to bool), which is how
GeometrySimple::GetSolid(x, y, z, medium) used to bind the medium to a
"tesselated" flag. That one cannot be decided from the declarations: every
bool parameter can absorb a pointer, and whether a caller would want to pass
one depends on the overload they expected to exist. It is caught by using
the API, as Tests/Geometry.test does.
"""

import glob
import os
import re
import sys

# Cases that are intentional, with the reason they are.
ALLOWED = {
    # RandomEngine is a CRTP base: it forwards to the derived class, which
    # is expected to define these. The hiding is commented in the header.
    ("RandomEngineRoot", "Draw"): "CRTP base forwards to the engine",
    ("RandomEngineRoot", "SetSeed"): "CRTP base forwards to the engine",
    ("RandomEngineRoot", "GetSeed"): "CRTP base forwards to the engine",
    ("RandomEngineRoot", "Print"): "CRTP base forwards to the engine",
    ("RandomEngineSTL", "Draw"): "CRTP base forwards to the engine",
    ("RandomEngineSTL", "SetSeed"): "CRTP base forwards to the engine",
    ("RandomEngineSTL", "GetSeed"): "CRTP base forwards to the engine",
    ("RandomEngineSTL", "Print"): "CRTP base forwards to the engine",
}

KEYWORDS = {"return", "if", "for", "while", "switch", "case", "else",
            "throw", "new", "delete", "sizeof", "using", "typedef"}


def split_params(s):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch in "<([":
            depth += 1
        elif ch in ">)]":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur)
    return [p.strip() for p in out]


def parameter_type(p):
    p = p.split("=")[0].strip()
    p = re.sub(r"\b[A-Za-z_]\w*\s*$", "", p).strip()
    return re.sub(r"\s+", " ", p)


def parse(headers):
    """Collect the methods declared directly in the body of each class."""
    classes = {}
    for path in headers:
        with open(path, newline="") as f:
            lines = f.read().replace("\r\n", "\n").split("\n")
        name, depth = None, 0
        for i, line in enumerate(lines):
            m = re.match(r"\s*class\s+([A-Za-z_]\w*)\s*(?::\s*(.+?))?\s*\{",
                         line)
            if m and "friend" not in line and ";" not in line:
                name = m.group(1)
                bases = []
                for b in (m.group(2) or "").split(","):
                    for kw in ("public", "protected", "private", "virtual"):
                        b = b.replace(kw, "")
                    b = b.split("<")[0].split("::")[-1].strip()
                    if b:
                        bases.append(b)
                classes[name] = {"bases": bases, "methods": {}, "using": set(),
                                 "file": os.path.basename(path)}
                depth = 1
                continue
            if name is None:
                continue
            # Only declarations directly inside the class body count; the
            # contents of an inline definition are at a deeper level.
            opened = line.count("{")
            closed = line.count("}")
            if depth == 1:
                u = re.match(r"\s*using\s+([A-Za-z_]\w*)::([A-Za-z_]\w*)\s*;",
                             line)
                if u:
                    classes[name]["using"].add(u.group(2))
                d = re.match(r"\s*(?:virtual\s+|static\s+|inline\s+|constexpr\s+)*"
                             r"([A-Za-z_][\w:<>,\s\*&]*?)\s+([A-Za-z_]\w*)\s*\((.*)$",
                             line)
                if d and d.group(1).strip() not in KEYWORDS and \
                        d.group(2) not in KEYWORDS:
                    decl, j = line, i
                    while j + 1 < len(lines) and not re.search(r"[;{]\s*$",
                                                               decl.rstrip()):
                        j += 1
                        decl += " " + lines[j].strip()
                        if j - i > 15:
                            break
                    args = ""
                    if "(" in decl and ")" in decl:
                        args = decl[decl.index("(") + 1:decl.rindex(")")]
                    classes[name]["methods"].setdefault(d.group(2), []).append(
                        {"override": "override" in decl,
                         "line": i + 1,
                         "types": [parameter_type(p) for p in
                                   split_params(args)]})
            depth += opened - closed
            if depth <= 0:
                name = None
    return classes


def ancestors(classes, c, seen=None):
    seen = seen or set()
    for b in classes.get(c, {}).get("bases", []):
        if b in classes and b not in seen:
            seen.add(b)
            yield b
            yield from ancestors(classes, b, seen)


def main(argv):
    directory = argv[1] if len(argv) > 1 else "Include/Garfield"
    headers = sorted(glob.glob(os.path.join(directory, "*.hh")))
    if not headers:
        print("no headers found in %s" % directory)
        return 1
    classes = parse(headers)
    problems = []

    # (a) Inherited names hidden by a declaration in a derived class.
    for name, info in sorted(classes.items()):
        for method, decls in sorted(info["methods"].items()):
            if method == name or method in info["using"]:
                continue
            if any(d["override"] for d in decls):
                continue
            for base in ancestors(classes, name):
                if method not in classes[base]["methods"]:
                    continue
                if (name, method) in ALLOWED:
                    break
                problems.append(
                    "%s::%s hides %s::%s (%s:%d)\n"
                    "    add \"using %s::%s;\" in a *public* section, or list "
                    "the case in ALLOWED" %
                    (name, method, base, method, info["file"],
                     decls[0]["line"], base, method))
                break

    print("Checked %d classes in %d headers." % (len(classes), len(headers)))
    for p in problems:
        print("  " + p)
    if problems:
        print("%d inherited method(s) made unreachable." % len(problems))
        return 1
    print("No inherited method is hidden.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
