#!/usr/bin/env python3
"""Flag C++ signature drift between the Garfield++ user guide and the headers.

This is a best-effort linter, *not* a full C++ parser. It scans the
``\\begin{lstlisting} ... \\end{lstlisting}`` blocks in the user-guide ``.tex``
sources for things that look like documented method/constructor declarations,
and checks them against the declarations found in ``Include/Garfield/*.hh``.

Two tiers of findings are reported:

  ERROR  A name documented in the guide does not exist as a method or
         constructor in any header (a renamed or removed API, e.g. the guide
         documenting ``DisableAttachment`` when only ``EnableAttachment``
         exists). These are high-confidence and fail CI.

  WARN   The name exists, but the documented number of arguments is not
         compatible with any overload found in the headers -- i.e. the doc
         shows more arguments than the largest overload, or fewer than the
         smallest overload's required (non-defaulted) argument count. This
         catches a bogus extra parameter or a call that has fundamentally
         changed arity (e.g. a 5-argument ``SetWeightingPotential`` when the
         header takes 4). Argument counting is robust to type-spelling drift
         (``int`` vs ``std::size_t``, missing ``const``/``&``), which is why
         those *stylistic* differences are deliberately NOT flagged here.

Exit status: 1 if there are any ERRORs (or any WARNs when ``--strict``),
otherwise 0.

Usage:
    check_signatures.py [--root DIR] [--strict] [--allow FILE] [-v]

An allowlist file (one bare method name per line, ``#`` comments allowed) can
be used to silence known false positives; pass it with ``--allow`` or place it
next to this script as ``signature_check_allow.txt``.
"""

import argparse
import os
import re
import sys

# --- C++ tokens we treat as "this parameter list is typed" -------------------
# Used only to distinguish a documented *declaration* (typed parameter list)
# from an example *call* (argument list of variables/literals).
TYPE_TOKENS = re.compile(
    r"\b(const|void|bool|char|short|int|long|float|double|unsigned|signed|"
    r"size_t|std|auto|"
    r"Medium|Component|Sensor|Solid|Geometry|Track|Shaper|Panel|TObject|"
    r"TF1|TF2|TPad|TCanvas|TH1|TGeo)\w*"
)
# A pointer/reference parameter such as "Component* cmp" or "Geometry& g".
TYPED_PTR_REF = re.compile(r"[A-Za-z_]\w*\s*[*&]\s*[A-Za-z_]")

# C++ keywords that can be followed by "(" but are not method names.
KEYWORDS = {
    "if", "for", "while", "switch", "return", "sizeof", "catch", "do",
    "else", "case", "throw", "new", "delete", "and", "or", "not",
    "static_cast", "dynamic_cast", "reinterpret_cast", "const_cast",
    "operator", "decltype", "alignof", "noexcept",
}

# Endings that confirm a header line is a declaration (not an expression).
DECL_TAIL = re.compile(r"^\s*(const\b|override\b|noexcept\b|final\b|"
                       r"=\s*0\b|=\s*default\b|=\s*delete\b|;|\{)")

# In the guide, an API reference signature is a *declaration* ending in ";"
# (optionally "const;"). Function *definitions* in example programs end in "{"
# and must not be treated as documented API.
DOC_DECL_TAIL = re.compile(r"^\s*(const\s+)?(override\s+)?;")


def match_paren(s, i):
    """Given s[i] == '(', return index of the matching ')', or -1."""
    depth = 0
    for j in range(i, len(s)):
        c = s[j]
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                return j
    return -1


def split_top_level(s, sep=","):
    """Split s on `sep`, ignoring separators nested in ()/[]/{}/<>."""
    parts, depth, cur = [], 0, []
    for c in s:
        if c in "([{<":
            depth += 1
        elif c in ")]}>":
            depth = max(0, depth - 1)
        if c == sep and depth == 0:
            parts.append("".join(cur))
            cur = []
        else:
            cur.append(c)
    parts.append("".join(cur))
    return parts


def count_args(params):
    """Return (required, total) argument counts for a parameter string."""
    p = params.strip()
    if p == "" or p == "void":
        return (0, 0)
    args = [a.strip() for a in split_top_level(p)]
    args = [a for a in args if a != ""]
    total = len(args)
    required = sum(1 for a in args if "=" not in a)
    return (required, total)


def looks_typed(params):
    """True if a parameter list looks like a declaration, not a call."""
    p = params.strip()
    if p == "" or p == "void":
        return True
    if TYPE_TOKENS.search(p):
        return True
    if TYPED_PTR_REF.search(p):
        return True
    return False


def strip_cpp_comments(code):
    """Remove // line comments and /* */ block comments."""
    code = re.sub(r"/\*.*?\*/", " ", code, flags=re.S)
    code = re.sub(r"//[^\n]*", "", code)
    return code


NAME_PAREN = re.compile(r"(~?[A-Za-z_]\w*)\s*\(")


def find_declarations(code, require_typed_or_decl):
    """Yield (name, required, total) for declaration-like constructs in `code`.

    `require_typed_or_decl`:
      "doc"    -> accept only if the parameter list looks typed (example-call
                  filtering); used for the guide listings.
      "header" -> accept only if what follows ")" confirms a declaration.
    """
    for m in NAME_PAREN.finditer(code):
        name = m.group(1)
        if name.startswith("~"):
            continue  # destructor
        if name in KEYWORDS:
            continue
        lparen = m.end() - 1
        rparen = match_paren(code, lparen)
        if rparen < 0:
            continue
        params = code[m.end():rparen]

        # Reject calls: name immediately preceded by '.' or '->' or '::' chain
        # that is an expression. Look at the char just before the name.
        pre = code[:m.start()].rstrip()
        if pre.endswith(".") or pre.endswith("->"):
            continue

        # The "head" is the return-type region on the same statement, back to
        # the previous statement boundary.
        boundary = max(pre.rfind(";"), pre.rfind("{"), pre.rfind("}"),
                       pre.rfind(")"))
        head = pre[boundary + 1:].strip()
        # A head containing expression punctuation means this is not a decl.
        if any(tok in head for tok in ("=", "<<", ">>", "(", "return")):
            continue
        # Head, if present, must look like a type (words, ::, <>, *, &, ~).
        if head and not re.fullmatch(r"[\w:<>,*&~\s]+", head):
            continue

        if require_typed_or_decl == "doc":
            # Need a typed parameter list (filters example calls) AND a ";"
            # terminator (filters example function definitions with a body).
            if not looks_typed(params):
                continue
            if not DOC_DECL_TAIL.match(code[rparen + 1:]):
                continue
        else:  # header
            tail = code[rparen + 1:]
            if not DECL_TAIL.match(tail):
                continue

        required, total = count_args(params)
        yield (name, required, total)


LISTING = re.compile(
    r"\\begin\{lstlisting\}(\[[^\]]*\])?(.*?)\\end\{lstlisting\}", re.S)


def is_cpp_listing(optarg):
    """False for listings explicitly tagged as a non-C++ language."""
    if not optarg:
        return True
    m = re.search(r"language\s*=\s*([A-Za-z0-9+]+)", optarg)
    if not m:
        return True
    return m.group(1).lower() in ("c++", "cpp")


def extract_doc_signatures(tex_path):
    """Return list of (name, required, total, line) from one .tex file."""
    with open(tex_path, encoding="utf-8", errors="replace") as f:
        text = f.read()
    results = []
    for m in LISTING.finditer(text):
        if not is_cpp_listing(m.group(1)):
            continue
        block = strip_cpp_comments(m.group(2))
        base_line = text.count("\n", 0, m.start(2)) + 1
        for name, required, total in find_declarations(block, "doc"):
            results.append((name, required, total, base_line))
    return results


def build_header_index(include_dir):
    """Map bare method/ctor name -> list of (required, total, file)."""
    index = {}
    for root, _dirs, files in os.walk(include_dir):
        for fn in sorted(files):
            if not fn.endswith((".hh", ".h")):
                continue
            path = os.path.join(root, fn)
            with open(path, encoding="utf-8", errors="replace") as f:
                code = strip_cpp_comments(f.read())
            for name, required, total in find_declarations(code, "header"):
                index.setdefault(name, []).append((required, total, fn))
    return index


def load_allowlist(path):
    names = set()
    if path and os.path.isfile(path):
        with open(path, encoding="utf-8") as f:
            for line in f:
                line = line.split("#", 1)[0].strip()
                if line:
                    names.add(line)
    return names


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    default_root = os.path.abspath(os.path.join(here, "..", ".."))
    default_allow = os.path.join(here, "signature_check_allow.txt")

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=default_root,
                    help="repository root (default: two levels up)")
    ap.add_argument("--allow", default=default_allow,
                    help="allowlist file of names to ignore")
    ap.add_argument("--strict", action="store_true",
                    help="treat WARN findings as failures too")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="also print a one-line summary of what was checked")
    args = ap.parse_args()

    include_dir = os.path.join(args.root, "Include", "Garfield")
    guide_dir = os.path.join(args.root, "Doc", "UserGuide")
    if not os.path.isdir(include_dir):
        sys.exit(f"error: no headers under {include_dir}")
    if not os.path.isdir(guide_dir):
        sys.exit(f"error: no user guide under {guide_dir}")

    allow = load_allowlist(args.allow)
    index = build_header_index(include_dir)

    errors, warns, checked = [], [], 0
    for fn in sorted(os.listdir(guide_dir)):
        if not fn.endswith(".tex"):
            continue
        tex_path = os.path.join(guide_dir, fn)
        for name, required, total, line in extract_doc_signatures(tex_path):
            checked += 1
            if name in allow:
                continue
            overloads = index.get(name)
            loc = f"{fn}:{line}"
            if not overloads:
                errors.append(
                    f"{loc}: ERROR documented '{name}(...)' not found in any "
                    f"header (renamed or removed?)")
                continue
            # doc shows `total` args; OK if some overload can accept that many.
            ok = any(req <= total <= tot for (req, tot, _f) in overloads)
            if not ok:
                spans = ", ".join(sorted({f"{req}-{tot}" if req != tot else str(tot)
                                          for (req, tot, _f) in overloads}))
                warns.append(
                    f"{loc}: WARN '{name}' documented with {total} argument(s); "
                    f"header overload arity is {spans}")

    for line in errors:
        print(line)
    for line in warns:
        print(line)

    if args.verbose:
        print(f"\nchecked {checked} documented signatures against "
              f"{len(index)} header names: "
              f"{len(errors)} error(s), {len(warns)} warning(s)")

    if errors or (args.strict and warns):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
