# SPDX-License-Identifier: MIT
"""Reference projection for planar small-sliding deformable contact."""
import itertools
import math


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return [x-y for x, y in zip(a, b)]


def stencils(nodes, elements, slave, master, normal):
    if not slave or not master or slave & master:
        raise ValueError("Contact faces need separate, nonempty mesh node sets. Do not fuse or merge the bodies.")
    faces = {}
    for tet in elements:
        for face in itertools.combinations(tet, 3):
            key = tuple(sorted(face))
            faces[key] = faces.get(key, 0) + 1
    exterior = [f for f, count in faces.items() if count == 1]
    master_faces = [f for f in exterior if set(f) <= master]
    slave_faces = [f for f in exterior if set(f) <= slave]
    if not master_faces or not slave_faces:
        raise ValueError("Both contact faces must be exterior faces of the combined volume mesh.")
    norm = math.sqrt(dot(normal, normal))
    normal = [x/norm for x in normal]
    for selected in (slave, master):
        distances = [dot(nodes[n], normal) for n in selected]
        if max(distances)-min(distances) > 1e-7:
            raise ValueError("Deformable contact currently requires planar, parallel faces.")
    areas = {}
    for face in slave_faces:
        a, b, c = [nodes[i] for i in face]
        u, v = sub(b, a), sub(c, a)
        cross = [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]
        area = math.sqrt(dot(cross, cross))/6
        for n in face:
            areas[n] = areas.get(n, 0)+area
    pairs = []
    for n, area in sorted(areas.items()):
        point = nodes[n]
        found = None
        for face in master_faces:
            a, b, c = [nodes[i] for i in face]
            u, v, w = sub(b, a), sub(c, a), sub(point, a)
            uu, uv, vv, wu, wv = dot(u,u), dot(u,v), dot(v,v), dot(w,u), dot(w,v)
            det = uu*vv-uv*uv
            if det <= 1e-24:
                continue
            beta, gamma = (vv*wu-uv*wv)/det, (uu*wv-uv*wu)/det
            weights = [1-beta-gamma, beta, gamma]
            if min(weights) >= -1e-9 and max(weights) <= 1+1e-9:
                weights = [max(0.0, min(1.0, x)) for x in weights]
                total = sum(weights)
                found = dict(node=n, master=list(face), weights=[x/total for x in weights],
                             normal=list(normal), area=area)
                break
        if found is None:
            raise ValueError("A body-A contact node projects outside body B's selected face. Select a fully overlapping pair (smaller face as A).")
        pairs.append(found)
    return pairs
