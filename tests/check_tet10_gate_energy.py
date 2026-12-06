"""Independent CPU force and work audit for the curved Tet10 gate fixture."""

from copy import deepcopy
from dataclasses import dataclass
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss


class Quadratic:
    """Build a polynomial interpolant from ordered natural node coordinates."""

    def __init__(self, corners, edges):
        corners = np.asarray(corners)
        nodes = np.vstack((corners, [(corners[i] + corners[j]) / 2 for i, j in edges]))
        self.dim = nodes.shape[1]
        self.powers = np.array([p for p in product(range(3), repeat=self.dim) if sum(p) <= 2])
        self.coefficients = np.linalg.inv(self.monomials(nodes, [0] * self.dim))

    def monomials(self, points, derivative):
        powers = self.powers - derivative
        factor = np.ones(len(powers))
        for d, order in enumerate(derivative):
            for k in range(order):
                factor *= self.powers[:, d] - k
        return np.prod(points[:, None, :] ** np.maximum(powers, 0), axis=2) * factor

    def values(self, points):
        return self.monomials(points, [0] * self.dim) @ self.coefficients

    def derivatives(self, points):
        return np.stack([self.monomials(points, derivative) @ self.coefficients
                         for derivative in np.eye(self.dim, dtype=int)], axis=2)

    def hessian(self, points):
        axes = np.eye(self.dim, dtype=int)
        return np.array([[self.monomials(points, a + b) @ self.coefficients for b in axes] for a in axes])


TET = Quadratic([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
                [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
TRI = Quadratic([[0, 0], [1, 0], [0, 1]], [(0, 1), (1, 2), (2, 0)])


def duffy(dim, order):
    x, w = leggauss(order)
    rule = tuple(zip((x + 1) / 2, w / 2))
    points, weights = [], []
    for entries in product(rule, repeat=dim):
        jacobian, weight, point = 1.0, 1.0, []
        for i, (coordinate, wi) in enumerate(entries):
            point.append(jacobian * coordinate)
            weight *= wi * (1 - coordinate) ** (dim - i - 1)
            jacobian *= 1 - coordinate
        points.append(point)
        weights.append(weight)
    return np.asarray(points), np.asarray(weights)


class Bulk:
    def __init__(self, job, rule):
        reference = np.asarray(job["nodes"])
        materials = {m["region"]: m for m in job["region_materials"]}
        natural = TET.derivatives(rule[0])
        self.elements = []
        for element in job["elements"]:
            ids = element["nodes"]
            jacobian = np.einsum("ai,qaj->qij", reference[ids], natural)
            det = np.linalg.det(jacobian)
            assert min(det) > 0
            gradient = natural @ np.linalg.inv(jacobian)
            material = materials[element["region"]]
            E, nu = material["young_modulus"], material["poisson_ratio"]
            mu = E / (2 * (1 + nu))
            self.elements.append((ids, gradient, rule[1] * det, mu, 2 * mu * nu / (1 - 2 * nu)))

    def evaluate(self, current):
        force, energy = np.zeros_like(current), 0.0
        for ids, gradient, weight, mu, lam in self.elements:
            F = np.einsum("ai,qaj->qij", current[ids], gradient)
            log_j = np.log(np.linalg.det(F))
            inverse_t = np.linalg.inv(F).transpose(0, 2, 1)
            P = mu * F + (lam * log_j - mu)[:, None, None] * inverse_t
            psi = .5 * mu * (np.sum(F * F, axis=(1, 2)) - 3) - mu * log_j + .5 * lam * log_j**2
            force[ids] += np.einsum("q,qij,qaj->ai", weight, P, gradient)
            energy += weight @ psi
        return force, energy


@dataclass
class Geometry:
    shape: np.ndarray
    master_shape: np.ndarray
    normal: np.ndarray
    gap: np.ndarray
    area: np.ndarray
    area_rate: np.ndarray | None


@dataclass
class ContactState:
    geometry: Geometry
    elastic: np.ndarray
    slip: np.ndarray
    normal_force: np.ndarray
    tangent_force: np.ndarray
    normal_energy: float
    tangent_energy: float
    dissipation: float
    spring_damping: float
    tangential_area: float
    release: float
    anchor_work: float
    kinematic_work: float


def unit(x):
    return x / np.linalg.norm(x, axis=1)[:, None]


class Interface:
    def __init__(self, job, rule):
        pair, = job["contact"]["pairs"]
        def face(role):
            surface, = (s for s in job["contact"]["surfaces"] if s["id"] == pair[role])
            face_ref, = surface["faces"]
            nodes = job["elements"][face_ref["element"]]["nodes"]
            opposite = face_ref["face"]
            corners = set(nodes[:opposite] + nodes[opposite + 1:4])
            boundary, = (f for f in job["boundary_faces"] if set(f["nodes"][:3]) == corners)
            return boundary["nodes"]
        self.slave, self.master = face("slave"), face("master")
        self.weights = rule[1]
        self.shape = TRI.values(rule[0])
        self.grad = TRI.derivatives(rule[0])
        self.kn = pair["penalty_N_per_mm3"]
        self.kt = pair["friction"]["tangential_stiffness_MPa_per_mm"]
        self.mu = pair["friction"]["coefficient"]
        assert pair.get("initial_gap_offset_mm", 0) == 0

    def geometry(self, current, velocity=None):
        x, master = current[self.slave], current[self.master]
        query = self.shape @ x
        edge = (master[1:3] - master[0]).T
        uv = np.linalg.lstsq(edge, (query - master[0]).T, rcond=None)[0].T
        hessian = np.einsum("deqa,ai->qide", TRI.hessian(uv), master)
        # This fixture has one smooth master and interior projections. Solve
        # stationarity directly from the distance Hessian in this chart.
        for _ in range(16):
            dx = np.einsum("qad,ai->qid", TRI.derivatives(uv), master)
            delta = TRI.values(uv) @ master - query
            gradient = np.einsum("qi,qid->qd", delta, dx)
            H = np.einsum("qid,qie->qde", dx, dx) + np.einsum("qi,qide->qde", delta, hessian)
            correction = np.linalg.solve(H, gradient[:, :, None])[:, :, 0]
            uv -= correction
            if np.max(np.abs(correction)) <= 1e-13:
                break
        else:
            raise AssertionError("independent master projection did not converge")
        assert np.min(uv) > 0 and np.max(uv.sum(axis=1)) < 1
        shape_m = TRI.values(uv)
        dx = np.einsum("qad,ai->qid", TRI.derivatives(uv), master)
        normal = unit(np.cross(dx[:, :, 0], dx[:, :, 1]))
        gap = np.einsum("qi,qi->q", query - shape_m @ master, normal)
        tangent = np.einsum("qad,ai->qid", self.grad, x)
        area_vector = np.cross(tangent[:, :, 0], tangent[:, :, 1])
        area = self.weights * np.linalg.norm(area_vector, axis=1)
        area_rate = None
        if velocity is not None:
            dv = np.einsum("qad,ai->qid", self.grad, velocity[self.slave])
            variation = np.cross(dv[:, :, 0], tangent[:, :, 1]) + np.cross(tangent[:, :, 0], dv[:, :, 1])
            area_rate = self.weights * np.einsum("qi,qi->q", unit(area_vector), variation)
        return Geometry(self.shape, shape_m, normal, gap, area, area_rate)

    def scatter(self, g, traction, shape):
        force = np.zeros(shape)
        force[self.slave] = g.shape.T @ (g.area[:, None] * traction)
        force[self.master] = -g.master_shape.T @ (g.area[:, None] * traction)
        return force

    def advance(self, old, previous, current):
        # The gate master is fixed. Keep elastic slip as a spatial vector
        # and rotate it between normals using Rodrigues' formula.
        assert np.array_equal(previous[self.master], current[self.master])
        g = self.geometry(current)
        active = g.gap < 0
        pressure = -self.kn * np.minimum(0, g.gap)
        e0 = np.zeros_like(g.normal)
        motion = np.zeros_like(e0)
        slip = np.zeros(len(active))
        area_work = released = 0.0
        if old is not None:
            prior = old.geometry
            persistent = active & (prior.gap < 0)
            axis = np.cross(prior.normal[persistent], g.normal[persistent])
            cosine = np.einsum("qi,qi->q", prior.normal[persistent], g.normal[persistent])
            cross = np.cross(axis, old.elastic[persistent])
            e0[persistent] = old.elastic[persistent] + cross + np.cross(axis, cross) / (1 + cosine[:, None])
            # Fixed master: prior projection plus its normal gap is the
            # prior slave point. The current increment is its tangent projection.
            travel = self.shape[persistent] @ (current - previous)[self.slave]
            n = g.normal[persistent]
            motion[persistent] = travel - np.einsum("qi,qi->q", travel, n)[:, None] * n
            slip = old.slip.copy()
            spring0 = .5 * self.kt * np.sum(old.elastic * old.elastic, axis=1)
            area_work = (g.area[persistent] - prior.area[persistent]) @ spring0[persistent]
            released = prior.area[~active] @ spring0[~active]
        predictor = e0 + motion
        magnitude = np.linalg.norm(predictor, axis=1)
        radius = self.mu * pressure / self.kt
        scale = np.ones_like(radius)
        yielded = magnitude > radius
        scale[yielded] = radius[yielded] / magnitude[yielded]
        elastic = predictor * scale[:, None]
        plastic_slip = np.linalg.norm(predictor - elastic, axis=1)
        traction = self.kt * elastic
        tangent = self.scatter(g, traction, current.shape)
        normal = self.scatter(g, -pressure[:, None] * g.normal, current.shape)
        spring = .5 * self.kt * g.area @ np.sum(elastic * elastic, axis=1)
        damping = .5 * self.kt * g.area @ np.sum((elastic - e0)**2, axis=1)
        work = g.area @ np.einsum("qi,qi->q", traction, motion)
        actual_motion = ((g.shape @ (current - previous)[self.slave]) -
                         (g.master_shape @ (current - previous)[self.master]))
        kinematic = g.area @ np.einsum("qi,qi->q", traction, actual_motion - motion)
        return ContactState(g, elastic, slip + plastic_slip, normal, tangent,
                            .5 * self.kn * g.area @ np.minimum(0, g.gap)**2, spring,
                            g.area @ (self.mu * pressure * plastic_slip), damping,
                            area_work, released, work, kinematic)


def path_work(bulk, interface, start, end, panels):
    """Integrate force work and the normal penalty's current-area term."""
    delta = end - start
    x, w = leggauss(4)
    bulk_work = normal_work = normal_area = 0.0
    for panel in range(panels):
        for node, weight in zip(x, w, strict=True):
            t = (panel + (node + 1) / 2) / panels
            weight /= 2 * panels
            position = start + t * delta
            force, _ = bulk.evaluate(position)
            geometry = interface.geometry(position, delta)
            gap = np.minimum(geometry.gap, 0)
            dg = np.einsum("qi,qi->q", (geometry.shape @ delta[interface.slave] -
                                        geometry.master_shape @ delta[interface.master]), geometry.normal)
            bulk_work += weight * np.sum(force * delta)
            normal_work += weight * interface.kn * (geometry.area @ (gap * dg))
            normal_area += weight * .5 * interface.kn * (geometry.area_rate @ gap**2)
    return np.array([bulk_work, normal_work, normal_area])


def max_error(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def audit(job, result, volume, surface):
    reference = np.asarray(job["nodes"])
    bulk, surface_pair = Bulk(job, volume), Interface(job, surface)
    bulk_fine = Bulk(job, duffy(3, 7))
    surface_fine = Interface(job, duffy(2, 10))
    fixed = sorted(3 * a["node"] + a["component"] for a in job["dirichlet"])
    free = sorted(set(range(reference.size)) - set(fixed))
    load = np.zeros_like(reference)
    for row in job.get("loads", []):
        load[row["node"], row["component"]] += row["value"]
    bulk_old, bulk_energy_old = bulk.evaluate(reference)
    contact_old = surface_pair.advance(None, reference, reference)
    fine_old = surface_fine.advance(None, reference, reference)
    assert not np.any(contact_old.geometry.gap < 0), "work audit assumes an open initial configuration"
    previous, previous_load, previous_reaction = reference, np.zeros_like(load), np.zeros_like(load)
    history = []
    for row in result["accepted_subincrements"]:
        position = reference + np.asarray(row["displacement_mm"]).reshape(reference.shape)
        delta = position - previous
        force, energy = bulk.evaluate(position)
        force_fine, energy_fine = bulk_fine.evaluate(position)
        contact = surface_pair.advance(contact_old, previous, position)
        fine = surface_fine.advance(fine_old, previous, position)
        traction = contact.normal_force + contact.tangent_force
        check = row["contact_interfaces"][0]
        applied = load * row["load_factor"]
        reaction = np.zeros_like(load)
        assert [d for d, _ in row["reactions_N"]] == fixed
        reaction.flat[fixed] = [value for _, value in row["reactions_N"]]
        reconstructed = force + traction - applied
        reaction_error = max_error(reaction.flat[fixed], reconstructed.flat[fixed])
        free_residual = float(np.linalg.norm(reconstructed.flat[free]))
        slave_force = -traction[surface_pair.slave].sum(axis=0)
        master_force = -traction[surface_pair.master].sum(axis=0)
        force_error = max(max_error(slave_force, check["slave_force_N"]),
                          max_error(master_force, check["master_force_N"]),
                          max_error(-contact.tangent_force[surface_pair.slave].sum(axis=0),
                                    check["tangential_slave_force_N"]))
        assert int(np.sum(contact.geometry.gap < 0)) == check["active_points"]
        assert max_error(contact.slip.max(), check["max_slip_mm"]) <= 1e-9
        assert max(reaction_error, free_residual, force_error) <= 1e-7, (
            row["step"], row["step_fraction"], reaction_error, free_residual, force_error)

        # All work/energies below are N mm. The normal pressure uses current
        # area but the solver force does not differentiate that area.
        external_work = .5 * np.sum((applied + previous_load) * delta)
        reaction_work = .5 * np.sum((reaction + previous_reaction) * delta)
        measured = external_work + reaction_work
        bulk_trap = .5 * np.sum((force + bulk_old) * delta)
        normal_trap = .5 * np.sum((contact.normal_force + contact_old.normal_force) * delta)
        tangent_trap = .5 * np.sum((contact.tangent_force + contact_old.tangent_force) * delta)
        bulk_path, normal_path, normal_area = path_work(bulk, surface_pair, previous, position, 24)
        coarse = path_work(bulk, surface_pair, previous, position, 8)
        temporal_error = max_error(np.array([bulk_path, normal_path, normal_area]), coarse)
        bulk_change = energy - bulk_energy_old
        normal_change = contact.normal_energy - contact_old.normal_energy
        spring_change = contact.tangent_energy - contact_old.tangent_energy
        bulk_identity = bulk_path - bulk_change
        normal_identity = normal_path + normal_area - normal_change
        tangent_balance = spring_change + contact.dissipation + contact.spring_damping + contact.release - contact.tangential_area
        tangent_identity = contact.anchor_work - tangent_balance
        tangent_endpoint = tangent_trap - np.sum(contact.tangent_force * delta)
        raw_remainder = measured - bulk_change - normal_change - spring_change - contact.dissipation
        corrected_work = (bulk_change + bulk_trap - bulk_path
                          + normal_change - normal_area + normal_trap - normal_path
                          + tangent_balance + tangent_endpoint + contact.kinematic_work)
        closure = measured - corrected_work
        history.append(dict(step=row["step"], fraction=row["step_fraction"], factor=row["load_factor"],
                            reaction_error_N=reaction_error, contact_error_N=force_error,
                            free_residual_N=free_residual, bulk_energy_N_mm=energy,
                            normal_energy_N_mm=contact.normal_energy, tangent_energy_N_mm=contact.tangent_energy,
                            reaction_work_N_mm=reaction_work, external_work_N_mm=external_work,
                            friction_dissipation_N_mm=contact.dissipation, spring_damping_N_mm=contact.spring_damping,
                            opening_release_N_mm=contact.release, normal_area_N_mm=normal_area,
                            tangent_area_N_mm=contact.tangential_area, bulk_trapezoid_N_mm=bulk_trap - bulk_path,
                            normal_trapezoid_N_mm=normal_trap - normal_path, tangent_trapezoid_N_mm=tangent_endpoint,
                            anchor_kinematics_N_mm=contact.kinematic_work, temporal_refinement_N_mm=temporal_error,
                            bulk_identity_N_mm=bulk_identity, normal_identity_N_mm=normal_identity,
                            tangent_identity_N_mm=tangent_identity, raw_remainder_N_mm=raw_remainder,
                            corrected_remainder_N_mm=closure,
                            bulk_spatial_force_N=max_error(force, force_fine),
                            bulk_spatial_energy_N_mm=abs(energy - energy_fine),
                            contact_spatial_force_N=max_error(slave_force,
                                -(fine.normal_force + fine.tangent_force)[surface_fine.slave].sum(axis=0)),
                            contact_spatial_dissipation_N_mm=abs(contact.dissipation - fine.dissipation)))
        previous, previous_load, previous_reaction = position, applied, reaction
        bulk_old, bulk_energy_old, contact_old, fine_old = force, energy, contact, fine
    return history


def solve(executable, out, name, job):
    source, result = out / f"{name}.job.json", out / f"{name}.result.json"
    source.write_text(json.dumps(job, indent=2))
    if result.exists():
        raise RuntimeError(f"Use a fresh audit directory rather than overwriting {result}")
    proc = subprocess.run([executable, source, result, "--checkpoint", out / f"{name}.chk.json"],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60)
    (out / f"{name}.log").write_text(proc.stdout)
    proc.check_returncode()
    return json.loads(result.read_text())


def main(executable, quadrature, out):
    out.mkdir(parents=True, exist_ok=True)
    points = np.loadtxt(quadrature)
    tetra, triangle = points[points[:, 0] == 4], points[points[:, 0] == 2]
    assert len(tetra) and len(triangle) == 25
    fixture = Path(__file__).with_name("fixtures") / "curved_tet10_frictional_gate_v2.json"
    job = json.loads(fixture.read_text())
    job["analysis"] = "nonlinear_neo_hookean"
    job["solver"] = {"record_accepted_subincrements": True}
    for name in ("nominal", "adaptive"):
        model = deepcopy(job)
        if name == "adaptive":
            model["solver"]["adaptive"] = dict(min_increment=.02, max_increment=.25, growth_factor=2)
        result = solve(executable, out, name, model)
        trace = result["accepted_subincrements"]
        assert len(trace) == (13 if name == "nominal" else 26)
        assert {row["step"] for row in trace} == set(range(1, 14))
        assert sum(row["step_fraction"] == 1 for row in trace) == 5
        saved = json.loads((out / f"{name}.chk.json").read_text())
        assert saved["accepted_subincrements"] == trace
        history = audit(model, result, (tetra[:, 1:4], tetra[:, 4]), (triangle[:, 1:3], triangle[:, 4]))
        (out / f"{name}-audit.json").write_text(json.dumps(history, indent=2, allow_nan=False) + "\n")
        report = {key: max(abs(row[key]) for row in history) for key in (
            "reaction_error_N", "contact_error_N", "free_residual_N", "raw_remainder_N_mm",
            "corrected_remainder_N_mm", "bulk_identity_N_mm", "normal_identity_N_mm", "tangent_identity_N_mm",
            "temporal_refinement_N_mm", "bulk_spatial_force_N", "bulk_spatial_energy_N_mm",
            "contact_spatial_force_N", "contact_spatial_dissipation_N_mm")}
        report["subincrements"] = len(history)
        report["total_friction_dissipation_N_mm"] = sum(row["friction_dissipation_N_mm"] for row in history)
        report["total_corrected_remainder_N_mm"] = sum(row["corrected_remainder_N_mm"] for row in history)
        report["total_reaction_work_N_mm"] = sum(row["reaction_work_N_mm"] for row in history)
        print(name, json.dumps(report), flush=True)
        assert report["total_friction_dissipation_N_mm"] > 0
        limits = {
            "corrected_remainder_N_mm": 5e-7,
            "total_corrected_remainder_N_mm": 2e-6,
            "bulk_identity_N_mm": 1e-10,
            "normal_identity_N_mm": 5e-7,
            "tangent_identity_N_mm": 1e-10,
            "temporal_refinement_N_mm": 2e-6,
            "bulk_spatial_force_N": 1e-8,
            "bulk_spatial_energy_N_mm": 1e-10,
            "contact_spatial_force_N": .02,
            "contact_spatial_dissipation_N_mm": 1e-4,
        }
        for key, limit in limits.items():
            assert abs(report[key]) <= limit, (name, key, report[key], limit)
    print("PASS independent Tet10 gate forces, work, dissipation and corrected energy balance")


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
