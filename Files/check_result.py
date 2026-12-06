#!/usr/bin/env python3
"""Is this ADEPT2 result file usable?

Usage: check_result.py FILE [PID PROPERTY]

Prints "ok" and exits 0 when FILE is a result file (schema adept2-result-1) with a finite value,
for the given PID and PROPERTY when they are named. Otherwise prints the reason on one line and
exits 1. Used by Files/checkpoint.sh to decide whether the structure step is finished.

A file is not usable when it is missing, is not JSON, has another schema, names another PID or
property, says "valid": false, or has a value that is not a finite number. A file without the key
"valid" (written before that key existed) is judged by its value alone.

Only the standard library is used, so the check works wherever Python does.
"""
import json
import math
import sys

SCHEMA = "adept2-result-1"


def check(path, pid=None, prop=None):
    try:
        with open(path, encoding="utf-8") as fh:
            rec = json.load(fh)
    except FileNotFoundError:
        return "file not found"
    except (OSError, ValueError) as exc:
        return f"not readable as JSON ({exc.__class__.__name__})"
    if not isinstance(rec, dict):
        return "not a JSON object"
    if rec.get("schema") != SCHEMA:
        return f"schema {rec.get('schema')!r}, expected {SCHEMA!r}"
    if pid is not None and str(rec.get("pid")) != pid:
        return f"written for PID {rec.get('pid')!r}, not {pid!r}"
    if prop is not None and str(rec.get("property")) != prop:
        return f"written for property {rec.get('property')!r}, not {prop!r}"
    if rec.get("valid") is False:
        return 'marked "valid": false'
    value = rec.get("value")
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        return f"value is {value!r}, not a finite number"
    return ""


def main():
    if len(sys.argv) not in (2, 4):
        sys.exit(__doc__)
    why = check(*sys.argv[1:])
    print(why or "ok")
    sys.exit(1 if why else 0)


if __name__ == "__main__":
    main()
