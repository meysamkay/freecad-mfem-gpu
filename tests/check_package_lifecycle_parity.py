"""Compare the submitted jobs and CPU results for package lifecycle runs."""

import json
import math
from pathlib import Path
import sys


DISPLACEMENT_TOLERANCE_MM = 1e-12
FORCE_TOLERANCE_N = 1e-9


def max_difference(before, after):
    assert all(math.isfinite(value) for value in (*before, *after))
    return max(abs(a - b) for a, b in zip(before, after, strict=True))


def reactions(result):
    return {(row["node"], row["component"]): row["value"] for row in result["reactions"]}


def check(root):
    phases = ("install", "update", "move")
    results = [json.loads((root / stage / "result.json").read_text()) for stage in phases]
    jobs = [json.loads((root / stage / "job.json").read_text()) for stage in phases]
    reference = results[0]
    reference_reactions = reactions(reference)
    assert len(reference_reactions) == len(reference["reactions"])
    assert max(math.hypot(*row) for row in reference["displacement"]) > 0.1
    assert max(map(abs, reference_reactions.values())) > 1.0
    for phase, result, job in zip(phases, results, jobs, strict=True):
        assert all(result[key] == reference[key] for key in
                   ("schema_version", "units", "status", "device", "nodes", "elements"))
        # FCStd can round a prescribed displacement on save/reopen.
        assert {k: v for k, v in job.items() if k != "dirichlet"} == {
            k: v for k, v in jobs[0].items() if k != "dirichlet"}
        for before, after in zip(jobs[0]["dirichlet"], job["dirichlet"], strict=True):
            assert (before["node"], before["component"]) == (after["node"], after["component"])
            assert abs(before["value"] - after["value"]) <= DISPLACEMENT_TOLERANCE_MM
        displacement = max(max_difference(before, after) for before, after in
                           zip(reference["displacement"], result["displacement"], strict=True))
        support = max_difference(reference["support_reaction_N"], result["support_reaction_N"])
        contact = max_difference(reference["contact_force_N"], result["contact_force_N"])
        nodal = reactions(result)
        assert len(nodal) == len(result["reactions"]) and nodal.keys() == reference_reactions.keys()
        nodal_error = max_difference(list(reference_reactions.values()),
                                     [nodal[key] for key in reference_reactions])
        assert displacement <= DISPLACEMENT_TOLERANCE_MM
        assert max(support, contact, nodal_error) <= FORCE_TOLERANCE_N
        print(f"{phase}: displacement {displacement:.3e} mm; support {support:.3e} N; "
              f"contact {contact:.3e} N; nodal reactions {nodal_error:.3e} N")
    print("PASS install, update and move match within displacement and force tolerances")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
