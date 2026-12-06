// SPDX-License-Identifier: MIT
// Reference-projection, frictionless small-sliding contact. Each stencil is
// one slave node and three master nodes; energy = k*A*min(g,0)^2/2.
#include <array>
#include <map>
#include <numeric>

struct DeformableContact {
  int count = 0;
  double penalty = 0;
  Array<int> nodes;
  Vector weights, normals, areas, gaps, limits;
  void init(const json &j, const Vector &coords, int nn) {
    if (!j.contains("contact") || j["contact"].value("type", "") != "deformable_small_sliding")
      return;
    const auto &c = j["contact"];
    penalty = number(c.at("penalty"));
    require(penalty > 0, "Penalty must be positive");
    count = c.at("pairs").size();
    require(count > 0, "No deformable contact pairs");
    nodes.SetSize(4 * count); weights.SetSize(4 * count); normals.SetSize(3 * count);
    areas.SetSize(count); gaps.SetSize(count); limits.SetSize(count);
    for (auto v : {&weights, &normals, &areas, &gaps, &limits}) v->UseDevice(true);
    std::map<std::array<int, 3>, int> faces;
    std::vector<int> parent(nn); std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int n) { while (parent[n] != n) n = parent[n]; return n; };
    for (const auto &tet : j.at("elements")) {
      for (int i = 1; i < 4; ++i) parent[root(int(tet[i]))] = root(int(tet[0]));
      for (int skip = 0; skip < 4; ++skip) {
        std::array<int, 3> f; int at = 0;
        for (int a = 0; a < 4; ++a) if (a != skip) f[at++] = tet[a];
        std::sort(f.begin(), f.end()); faces[f]++;
      }
    }
    std::set<int> seen;
    const auto X = coords.HostRead();
    for (int p = 0; p < count; ++p) {
      const auto &q = c["pairs"][p];
      require(q.at("master").size() == 3 && q.at("weights").size() == 3 && q.at("normal").size() == 3,
              "Contact requires a three-node master triangle, weights and normal");
      int slave = nodes[4*p] = index(q.at("node"), nn);
      require(seen.insert(slave).second, "Duplicate deformable contact slave node");
      weights[4*p] = 1;
      double sum = 0, norm = 0;
      std::array<int, 3> tri;
      for (int a = 0; a < 3; ++a) {
        tri[a] = nodes[4*p+a+1] = index(q["master"][a], nn);
        require(root(slave) != root(tri[a]), "Deformable contact requires disconnected bodies");
        double w = number(q["weights"][a]);
        require(w >= 0 && w <= 1, "Invalid contact interpolation weight");
        weights[4*p+a+1] = -w; sum += w;
        normals[3*p+a] = number(q["normal"][a]);
        norm += normals[3*p+a]*normals[3*p+a];
      }
      require(std::abs(sum-1) < 1e-10 && std::abs(norm-1) < 1e-10, "Contact weights/normal are not normalized");
      auto key = tri; std::sort(key.begin(), key.end());
      require(faces[key] == 1, "Contact master must be an exterior mesh triangle");
      areas[p] = number(q.at("area"));
      require(areas[p] > 0, "Contact nodal area must be positive");
      double delta[3] = {}, e[3], f[3], cross[3], maxedge = 0;
      for (int i = 0; i < 3; ++i) {
        for (int a = 0; a < 4; ++a) delta[i] += weights[4*p+a]*X[3*nodes[4*p+a]+i];
        e[i] = X[3*tri[1]+i]-X[3*tri[0]+i];
        f[i] = X[3*tri[2]+i]-X[3*tri[0]+i];
      }
      for (int i=0; i<3; ++i) cross[i]=e[(i+1)%3]*f[(i+2)%3]-e[(i+2)%3]*f[(i+1)%3];
      double twicearea = 0, gap = 0;
      for (int i=0; i<3; ++i) { twicearea += cross[i]*cross[i]; gap += delta[i]*normals[3*p+i]; }
      twicearea = std::sqrt(twicearea);
      require(twicearea > 1e-14, "Degenerate contact master triangle");
      for (int a=0; a<3; ++a) {
        double len=0;
        for(int i=0;i<3;++i) { double v=X[3*tri[a]+i]-X[3*tri[(a+1)%3]+i]; len+=v*v; }
        maxedge=std::max(maxedge,std::sqrt(len));
      }
      limits[p] = 0.1*twicearea/maxedge; // ten percent of minimum triangle altitude
      double tangential=0, align=0;
      for(int i=0;i<3;++i) {
        double v=delta[i]-gap*normals[3*p+i]; tangential+=v*v;
        align+=cross[i]*normals[3*p+i]/twicearea;
      }
      require(std::abs(align) > 1-1e-8 && std::sqrt(tangential) < 1e-7*maxedge,
              "Contact reference projection is not on the master triangle");
      require(gap >= -1e-7, "Initial deformable contact penetration is not supported");
      gaps[p] = gap;
    }
  }
  // mode 0: residual, 1: tangent-vector product, 2: tangent diagonal.
  void add(Vector &y, const Vector &u, int mode, const Array<int> &fixed,
           const Vector *direction = nullptr) const {
    if (!count) return;
    auto Y=y.ReadWrite(); const auto U=u.Read();
    const auto Z=direction ? direction->Read() : U;
    const auto C=nodes.Read(), F=fixed.Read();
    const auto W=weights.Read(), N=normals.Read(), A=areas.Read(), G=gaps.Read();
    double k=penalty;
    forall(count, [=] MFEM_HOST_DEVICE(int p) {
      double gap=G[p], dot=0;
      for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        int d=3*C[4*p+a]+i; double b=W[4*p+a]*N[3*p+i];
        gap+=b*U[d]; dot+=b*(F[d] ? 0 : Z[d]);
      }
      if(gap<0) for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        int d=3*C[4*p+a]+i; double b=W[4*p+a]*N[3*p+i];
        AtomicAdd(Y[d], k*A[p]*b*(mode==0 ? gap : (mode==1 ? dot : b)));
      }
    });
  }
  json diagnostics(const Vector &u, const Vector &coords) const {
    const auto U=u.HostRead(), X=coords.HostRead(), W=weights.HostRead(), N=normals.HostRead();
    const auto A=areas.HostRead(), G=gaps.HostRead(), L=limits.HostRead();
    const auto C=nodes.HostRead();
    double force[3]={}, master[3]={}, penetration=0, slipratio=0, angle=0;
    int active=0;
    for(int p=0;p<count;++p) {
      double relative[3]={}, gap=G[p];
      for(int i=0;i<3;++i) {
        for(int a=0;a<4;++a) relative[i]+=W[4*p+a]*U[3*C[4*p+a]+i];
        gap+=relative[i]*N[3*p+i];
      }
      double dn=gap-G[p], slip=0;
      for(int i=0;i<3;++i) { double v=relative[i]-dn*N[3*p+i]; slip+=v*v; }
      slipratio=std::max(slipratio,std::sqrt(slip)/L[p]);
      double e[3], f[3], cross[3], norm=0, alignment=0;
      for(int i=0;i<3;++i) {
        int a=3*C[4*p+1]+i,b=3*C[4*p+2]+i,c=3*C[4*p+3]+i;
        e[i]=X[b]+U[b]-X[a]-U[a]; f[i]=X[c]+U[c]-X[a]-U[a];
      }
      for(int i=0;i<3;++i) { cross[i]=e[(i+1)%3]*f[(i+2)%3]-e[(i+2)%3]*f[(i+1)%3]; norm+=cross[i]*cross[i]; }
      require(norm>1e-28,"Deformed contact triangle is degenerate");
      for(int i=0;i<3;++i) alignment+=cross[i]*N[3*p+i]/std::sqrt(norm);
      double re[3], rf[3], reference=0;
      for(int i=0;i<3;++i) {
        re[i]=X[3*C[4*p+2]+i]-X[3*C[4*p+1]+i];
        rf[i]=X[3*C[4*p+3]+i]-X[3*C[4*p+1]+i];
      }
      for(int i=0;i<3;++i) reference+=(re[(i+1)%3]*rf[(i+2)%3]-re[(i+2)%3]*rf[(i+1)%3])*N[3*p+i];
      alignment *= reference < 0 ? -1 : 1;
      angle=std::max(angle,std::acos(std::max(-1.,std::min(1.,alignment)))*180/3.141592653589793);
      if(gap<0) {
        active++; penetration=std::max(penetration,-gap);
        for(int i=0;i<3;++i) {
          double v=-penalty*A[p]*gap*N[3*p+i]; force[i]+=v;
          for(int a=1;a<4;++a) master[i]+=W[4*p+a]*v;
        }
      }
    }
    require(slipratio <= 1, "Small-sliding contact limit exceeded (10% of master triangle altitude); large sliding is unsupported");
    require(angle <= 5, "Contact surface rotated more than 5 degrees; finite-sliding contact is unsupported");
    return {{"slave_force_N",{force[0],force[1],force[2]}},
            {"master_force_N",{master[0],master[1],master[2]}},
            {"max_penetration_mm",penetration},{"active_nodes",active},
            {"max_slip_limit_ratio",slipratio},{"max_master_rotation_deg",angle}};
  }
};
