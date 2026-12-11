#!/usr/bin/env python3
"""Validate every magic_summary.json written by SUMMARY_JSON under a directory (V7 of task 07).

Usage (inside the magic-devtools image, which has the third-party `jsonschema` package):

    nfx shell -c 'python3 modules/local/summary_json/tests/check_summary_schema.py "$NFT_WORKDIR"'   # from magic-rnaseq
    python3 check_summary_schema.py [--schema PATH] DIRECTORY

1. Checks assets/summary.schema.json itself with Draft202012Validator.check_schema.
2. Finds every Nextflow work directory under DIRECTORY whose .command.sh contains the marker
   MAGIC_SUMMARY_JSON_TEMPLATE (the rendered SUMMARY_JSON template, in the module's own nf-test
   work directories and in pipeline runs), and in it every non-empty *.json file directly in the
   work directory (the summary is the only one; staged inputs are links to directories).
3. Validates each against the schema, then validates five mutated copies of the first one, each
   of which must be rejected: an extra top-level key; qc_status "bad"; six top_hits; a de block
   without skipped_contrasts; a bbsplit block with unit "bases".

Prints the number of summaries checked. Exit 0 when at least one was found and every check passed.
The schema is located from this file's position (magic-rnaseq/assets/summary.schema.json), not
from the current directory, unless --schema is given.
"""

import argparse
import copy
import json
import sys
from pathlib import Path

MARKER = "MAGIC_SUMMARY_JSON_TEMPLATE"


def find_summaries(root):
    found = []
    for command in sorted(root.rglob(".command.sh")):
        try:
            if MARKER not in command.read_text(encoding="utf-8", errors="replace"):
                continue
        except OSError:
            continue
        for candidate in sorted(command.parent.glob("*.json")):
            if candidate.is_file() and not candidate.is_symlink() and candidate.stat().st_size > 0:
                found.append(candidate)
    return found


def mutations(summary):
    extra = copy.deepcopy(summary)
    extra["unexpected_key"] = 1
    yield "extra top-level key", extra

    bad_status = copy.deepcopy(summary)
    if not bad_status["samples"]:
        bad_status["samples"].append({"id": "PRJ000_S01", "pipeline_status": "ok", "qc_status": "pass",
                                      "flags": {"alignment": "pass", "read_depth": "pass"},
                                      "uniquely_mapped_pct": None, "aligned_reads": None, "duplication_pct": None,
                                      "bbsplit": {"status": "not_run", "unit": None, "reads_in": None, "reads_kept": None,
                                                  "pct_kept": None, "reads_ambiguous": None, "reads_other_only": None,
                                                  "reads_unassigned": None, "pct_unassigned": None, "other_genomes": []},
                                      "kraken": {"status": "not_run", "reads_screened": None, "unclassified_pct": None,
                                                 "top_hits": []}})
    bad_status["samples"][0]["qc_status"] = "bad"
    yield "qc_status bad", bad_status

    six_hits = copy.deepcopy(bad_status)
    six_hits["samples"][0]["qc_status"] = "pass"
    six_hits["samples"][0]["kraken"]["top_hits"] = [
        {"name": "Taxon " + str(i), "rank": "S", "pct_screened": 1.0, "pct_library": 0.1} for i in range(6)
    ]
    yield "six top_hits", six_hits

    bad_unit = copy.deepcopy(bad_status)
    bad_unit["samples"][0]["qc_status"] = "pass"
    bad_unit["samples"][0]["bbsplit"]["unit"] = "bases"
    yield "bbsplit unit bases", bad_unit

    no_skipped = copy.deepcopy(summary)
    del no_skipped["de"]["skipped_contrasts"]
    yield "de without skipped_contrasts", no_skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--schema", type=Path,
                        default=Path(__file__).resolve().parents[4] / "assets" / "summary.schema.json")
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()

    try:
        from jsonschema import Draft202012Validator
    except ImportError:
        print("check_summary_schema: the jsonschema package is not available (run inside magic-devtools)", file=sys.stderr)
        return 2

    schema = json.loads(args.schema.read_text(encoding="utf-8"))
    Draft202012Validator.check_schema(schema)
    validator = Draft202012Validator(schema)
    print("schema OK: " + str(args.schema))

    summaries = find_summaries(args.directory)
    failures = 0
    for path in summaries:
        data = json.loads(path.read_text(encoding="utf-8"))
        errors = sorted(validator.iter_errors(data), key=lambda e: list(e.absolute_path))
        if errors:
            failures += 1
            for error in errors[:10]:
                print("INVALID " + str(path) + ": /" + "/".join(str(p) for p in error.absolute_path) + ": " + error.message)
    print("summaries checked: " + str(len(summaries)) + ", invalid: " + str(failures))
    if not summaries:
        print("no SUMMARY_JSON output found under " + str(args.directory), file=sys.stderr)
        return 1

    first = json.loads(summaries[0].read_text(encoding="utf-8"))
    for label, mutated in mutations(first):
        if validator.is_valid(mutated):
            failures += 1
            print("MUTATION ACCEPTED (must be rejected): " + label)
        else:
            print("mutation rejected: " + label)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
