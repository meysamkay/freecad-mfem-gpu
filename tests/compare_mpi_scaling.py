# SPDX-License-Identifier: MIT
"""Compare one- and two-rank measurements of the same distributed fixtures."""

import argparse
import json
from pathlib import Path


def compare(one, two):
    assert one["ranks"] == 1 and two["ranks"] == 2
    assert one["repetitions"] == two["repetitions"] == 24
    a, b = one["structural_force_by_id_N"], two["structural_force_by_id_N"]
    assert a and a.keys() == b.keys()
    assert all(len(a[node]) == len(b[node]) == 3 for node in a)
    error = max(abs(x - y) for node in a for x, y in zip(a[node], b[node]))
    assert error <= 1e-9, error
    summary = {"max_structural_difference_N": error, "repetitions": one["repetitions"]}

    for family in ("structure", "contact"):
        measurements = []
        for result in (one, two):
            rows = [rank[family] for rank in result["rank_metrics"]]
            assert len(rows) == result["ranks"]
            assert all(row["bulk_collectives"] == 2 * result["repetitions"] for row in rows)
            assert all(0 <= row["bulk_mpi_seconds"] <= row["seconds"] for row in rows)
            payload = sum(row["off_rank_payload_bytes"] for row in rows)
            assert payload == 0 if result["ranks"] == 1 else payload > 0
            measurements.append({
                "ranks": result["ranks"],
                "max_rank_wall_s": max(row["seconds"] for row in rows),
                "max_rank_bulk_mpi_s": max(row["bulk_mpi_seconds"] for row in rows),
                "global_off_rank_payload_bytes": payload,
            })
            if family == "structure":
                assert sum(row["local_elements"] for row in rows) == 6144
                measurements[-1]["peak_host_rss_KiB_by_rank"] = [
                    row["host_process_peak_rss_KiB"] for row in rows]
                if rows[0]["backend"] == "cuda":
                    assert all(row["device_storage_verified"] and row["kernel_launches_per_action"] > 0
                               and row["transport"] == "host_staged_mpi" for row in rows)
                    assert len({row["gpu_uuid"] for row in result["rank_metrics"]}) == result["ranks"]
                    measurements[-1]["operator_device_bytes_by_rank"] = [
                        row["device_operator_buffer_bytes"] for row in rows]
            else:
                assert sum(row["owned_candidates"] for row in rows) == 1
                assert all(row["backend"] == "cpu" and row["master_and_slave_force_N"] == [-25., 25.]
                           for row in rows)
        assert one["rank_metrics"][0][family]["backend"] == two["rank_metrics"][0][family]["backend"]
        summary[family] = {"measurements": measurements, "one_over_two_wall_ratio":
                           measurements[0]["max_rank_wall_s"] / measurements[1]["max_rank_wall_s"]}
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("two", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(json.loads(args.one.read_text()), json.loads(args.two.read_text())),
                     indent=2, allow_nan=False))
