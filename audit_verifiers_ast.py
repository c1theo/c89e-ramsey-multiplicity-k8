"""AST static audit of verify_c89e_v1.py and verify_c89e_v2.py (runs under python -B -O -I -S).

Checks:
  1. Zero float literals (ast.Constant with isinstance(value, float)) in both verifiers.
  2. Zero true-division operators (ast.Div, '/') in both verifiers.
  3. Zero assert statements (ast.Assert) in both verifiers.
  4. Zero float() / complex() / eval() / exec() calls in both verifiers.
  5. Pure stdlib imports only; V2 must NOT import `fractions`.
  6. Strict JSON hooks (`parse_float` and `parse_constant`) explicitly passed to json.loads in both.
  7. Zero shared top-level or nested helper function names between V1 and V2 outside `main`.
"""

import ast
import sys
from pathlib import Path

ALLOWED_STDLIB_V1 = {"json", "math", "sys", "time", "fractions", "pathlib"}
ALLOWED_STDLIB_V2 = {"itertools", "json", "math", "sys", "time", "pathlib"}
BANNED_CALLS = {"float", "complex", "eval", "exec", "__import__"}


def audit_file(path_obj, allowed_imports, label):
    src = path_obj.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path_obj))
    errors = []
    imports = set()
    func_names = set()
    has_parse_float = False
    has_parse_constant = False

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            errors.append(label + ": float/complex literal at line " + str(node.lineno))
        elif isinstance(node, ast.Div):
            errors.append(label + ": ast.Div '/' operator found")
        elif isinstance(node, ast.Assert):
            errors.append(label + ": ast.Assert statement at line " + str(node.lineno))
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                imports.add(root)
                if root not in allowed_imports:
                    errors.append(label + ": disallowed import '" + alias.name + "' at line " + str(node.lineno))
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            imports.add(mod)
            if mod not in allowed_imports:
                errors.append(label + ": disallowed from-import '" + str(node.module) + "' at line " + str(node.lineno))
        elif isinstance(node, ast.FunctionDef):
            func_names.add(node.name)
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in BANNED_CALLS:
                errors.append(label + ": banned call '" + node.func.id + "' at line " + str(node.lineno))
            if isinstance(node.func, ast.Attribute) and node.func.attr == "loads":
                kw_names = {kw.arg for kw in node.keywords}
                if "parse_float" in kw_names:
                    has_parse_float = True
                if "parse_constant" in kw_names:
                    has_parse_constant = True

    if not has_parse_float:
        errors.append(label + ": missing json.loads(..., parse_float=...)")
    if not has_parse_constant:
        errors.append(label + ": missing json.loads(..., parse_constant=...)")
    return errors, imports, func_names


def main():
    root = Path(__file__).resolve().parent
    v1_path = root / "verify_c89e_v1.py"
    v2_path = root / "verify_c89e_v2.py"

    e1, imp1, fn1 = audit_file(v1_path, ALLOWED_STDLIB_V1, "V1")
    e2, imp2, fn2 = audit_file(v2_path, ALLOWED_STDLIB_V2, "V2")
    all_err = e1 + e2

    if "fractions" in imp2:
        all_err.append("V2 must not import fractions")

    shared = (fn1 & fn2) - {"main"}
    if shared:
        all_err.append("Shared helper function names outside main: " + str(sorted(shared)))

    if all_err:
        for msg in all_err:
            print("FAIL:", msg, file=sys.stderr)
        sys.exit(1)

    print("AST AUDIT PASS:")
    print("  V1 imports:", sorted(imp1), "| functions:", len(fn1))
    print("  V2 imports:", sorted(imp2), "| functions:", len(fn2))
    print("  Shared helper names outside main: 0")
    print("  Float literals: 0 | ast.Div '/': 0 | ast.Assert: 0 | Strict JSON hooks: PASS")


if __name__ == "__main__":
    main()
