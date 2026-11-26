# Export Status of `container` Class Methods

This table shows which public methods from `container` and its base classes
(`container_base`, `wall_list`, `voro_base`) are exported to Julia via CxxWrap.jl.

The reference is the installed Voro++ 0.4.6 headers in
`../voro/_install/include`, which are the headers this wrapper is built against.
The **Exported As** column lists the raw CxxWrap names registered in
`src/wrapper.cpp` and `src/containers.cpp`.

| Method | Signature | Exported As | Status |
|--------|-----------|-------------|--------|
| **Constructor** |
| `container` | `container(double ax_, double bx_, double ay_, double by_, double az_, double bz_, int nx_, int ny_, int nz_, bool xperiodic_, bool yperiodic_, bool zperiodic_, int init_mem)` | `Container(...)` | ✅ Exported |
| **Geometry / Data Access** |
| `ax`, `bx`, `ay`, `by`, `az`, `bz` | `const double` (from `container_base`) | `__cxxwrap_bounds(con)` → `CxxBoxBounds` | ✅ Exported (helper) |
| `xperiodic`, `yperiodic`, `zperiodic` | `const bool` (from `container_base`) | `__cxxwrap_periodic(con)` → `CxxPBC` | ✅ Exported (helper) |
| `max_radius` | `double` (not a member of `container`/`radius_mono`) | `__cxxwrap_max_radius(con)` → `0.5` | ⚠️ Exported as a dummy value |
| **Inherited from `container_base`** |
| `point_inside` | `bool point_inside(double x, double y, double z)` | `__cxxwrap_point_inside(con, x, y, z)` | ✅ Exported |
| `region_count` | `void region_count()` | — | ❌ Not exported |
| `initialize_voronoicell` | `template<class v_cell> bool initialize_voronoicell(...)` | — | ❌ Not exported |
| `initialize_search` | `void initialize_search(int ci, int cj, int ck, int ijk, int &i, int &j, int &k, int &disp)` | — | ❌ Not exported |
| `frac_pos` | `void frac_pos(double x, double y, double z, double ci, double cj, double ck, double &fx, double &fy, double &fz)` | — | ❌ Not exported |
| `region_index` | `int region_index(int ci, int cj, int ck, int ei, int ej, int ek, double &qx, double &qy, double &qz, int &disp)` | — | ❌ Not exported |
| `draw_domain_gnuplot` | `void draw_domain_gnuplot(FILE *fp = stdout)` | `__cxxwrap_draw_domain_gnuplot(con, fp)` | ✅ Exported |
| `draw_domain_gnuplot` | `void draw_domain_gnuplot(const char *filename)` | `__cxxwrap_draw_domain_gnuplot(con, filename)` | ✅ Exported |
| `draw_domain_pov` | `void draw_domain_pov(FILE *fp = stdout)` | `__cxxwrap_draw_domain_pov(con, fp)` | ✅ Exported |
| `draw_domain_pov` | `void draw_domain_pov(const char *filename)` | `__cxxwrap_draw_domain_pov(con, filename)` | ✅ Exported |
| `total_particles` | `int total_particles()` | `__cxxwrap_total_particles(con)` | ✅ Exported |
| **Inherited from `wall_list`** |
| `add_wall` | `void add_wall(wall *w)` | — | ❌ Not exported (generic pointer) |
| `add_wall` | `void add_wall(wall &w)` | — | ❌ Not exported (generic reference) |
| `add_wall` | `void add_wall(wall_list &wl)` | — | ❌ Not exported |
| `add_wall` | `void add_wall(wall &w)` (with `w::WallPlane`) | `__cxxwrap_add_wall!(con, w)` | ✅ Exported (specific type) |
| `add_wall` | `void add_wall(wall &w)` (with `w::WallSphere`) | `__cxxwrap_add_wall!(con, w)` | ✅ Exported (specific type) |
| `add_wall` | `void add_wall(wall &w)` (with `w::WallCylinder`) | `__cxxwrap_add_wall!(con, w)` | ✅ Exported (specific type) |
| `add_wall` | `void add_wall(wall &w)` (with `w::WallCone`) | `__cxxwrap_add_wall!(con, w)` | ✅ Exported (specific type) |
| `point_inside_walls` | `bool point_inside_walls(double x, double y, double z)` | `__cxxwrap_point_inside_walls(con, x, y, z)` | ✅ Exported |
| `apply_walls` | `template<class c_class> bool apply_walls(c_class &c, double x, double y, double z)` | `__cxxwrap_apply_walls!(vc, con, x, y, z)` | ✅ Exported (specific cell type) |
| `deallocate` | `void deallocate()` | — | ❌ Not exported |
| **Inherited from `voro_base`** |
| `contains_neighbor` | `bool contains_neighbor(const char *format)` | — | ❌ Not exported |
| **Particle Management** |
| `clear` | `void clear()` | `__cxxwrap_clear!(con)` | ✅ Exported |
| `put` | `void put(int n, double x, double y, double z)` | `__cxxwrap_put!(con, id, x, y, z)` | ✅ Exported |
| `put` | `void put(particle_order &vo, int n, double x, double y, double z)` | `__cxxwrap_put!(con, ord, id, x, y, z)` | ✅ Exported |
| `import` | `void import(FILE *fp = stdin)` | `__cxxwrap_import!(con, fp)` | ✅ Exported |
| `import` | `void import(particle_order &vo, FILE *fp = stdin)` | `__cxxwrap_import!(con, ord, fp)` | ✅ Exported |
| `import` | `void import(const char *filename)` | `__cxxwrap_import!(con, filename)` | ✅ Exported |
| `import` | `void import(particle_order &vo, const char *filename)` | `__cxxwrap_import!(con, ord, filename)` | ✅ Exported |
| `compute_all_cells` | `void compute_all_cells()` | `__cxxwrap_compute_all_cells(con)` | ✅ Exported |
| `sum_cell_volumes` | `double sum_cell_volumes()` | `__cxxwrap_sum_cell_volumes(con)` | ✅ Exported |
| **Cell Computation** |
| `find_voronoi_cell` | `bool find_voronoi_cell(double x, double y, double z, double &rx, double &ry, double &rz, int &pid)` | `__cxxwrap_find_voronoi_cell(con, x, y, z)` → `CxxParticleInfo` | ✅ Exported (lambda; `r` is a dummy `0.5`) |
| `compute_cell` | `template<class v_cell, class c_loop> bool compute_cell(v_cell &c, c_loop &vl)` | `__cxxwrap_compute_cell!(vc, con, cl)` | ✅ Exported (specific loop/cell types) |
| `compute_cell` | `template<class v_cell> bool compute_cell(v_cell &c, int ijk, int q)` | `__cxxwrap_compute_cell!(vc, con, ijk, q)` | ✅ Exported (specific cell type) |
| `compute_ghost_cell` | `template<class v_cell> bool compute_ghost_cell(v_cell &c, double x, double y, double z)` | `__cxxwrap_compute_ghost_cell!(vc, con, x, y, z)` | ✅ Exported (specific cell type) |
| **Particle Output (text)** |
| `draw_particles` | `template<class c_loop> void draw_particles(c_loop &vl, FILE *fp)` | — | ❌ Not exported |
| `draw_particles` | `void draw_particles(FILE *fp = stdout)` | `__cxxwrap_draw_particles(con, fp)` | ✅ Exported |
| `draw_particles` | `void draw_particles(const char *filename)` | `__cxxwrap_draw_particles(con, filename)` | ✅ Exported |
| **Particle Output (POV-Ray)** |
| `draw_particles_pov` | `template<class c_loop> void draw_particles_pov(c_loop &vl, FILE *fp)` | — | ❌ Not exported |
| `draw_particles_pov` | `void draw_particles_pov(FILE *fp = stdout)` | `__cxxwrap_draw_particles_pov(con, fp)` | ✅ Exported |
| `draw_particles_pov` | `void draw_particles_pov(const char *filename)` | `__cxxwrap_draw_particles_pov(con, filename)` | ✅ Exported |
| **Cell Output (Gnuplot)** |
| `draw_cells_gnuplot` | `template<class c_loop> void draw_cells_gnuplot(c_loop &vl, FILE *fp)` | — | ❌ Not exported |
| `draw_cells_gnuplot` | `void draw_cells_gnuplot(FILE *fp = stdout)` | `__cxxwrap_draw_cells_gnuplot(con, fp)` | ✅ Exported |
| `draw_cells_gnuplot` | `void draw_cells_gnuplot(const char *filename)` | `__cxxwrap_draw_cells_gnuplot(con, filename)` | ✅ Exported |
| **Cell Output (POV-Ray)** |
| `draw_cells_pov` | `template<class c_loop> void draw_cells_pov(c_loop &vl, FILE *fp)` | — | ❌ Not exported |
| `draw_cells_pov` | `void draw_cells_pov(FILE *fp = stdout)` | `__cxxwrap_draw_cells_pov(con, fp)` | ✅ Exported |
| `draw_cells_pov` | `void draw_cells_pov(const char *filename)` | `__cxxwrap_draw_cells_pov(con, filename)` | ✅ Exported |
| **Custom Output** |
| `print_custom` | `template<class c_loop> void print_custom(c_loop &vl, const char *format, FILE *fp)` | — | ❌ Not exported |
| `print_custom` | `void print_custom(const char *format, FILE *fp = stdout)` | — | ❌ Not exported |
| `print_custom` | `void print_custom(const char *format, const char *filename)` | — | ❌ Not exported |

## Public Data Members

| Member | Type | Exported As | Status |
|--------|------|-------------|--------|
| `ax`, `bx`, `ay`, `by`, `az`, `bz` | `const double` | `__cxxwrap_bounds(con)` | ✅ Exported (aggregate helper) |
| `xperiodic`, `yperiodic`, `zperiodic` | `const bool` | `__cxxwrap_periodic(con)` | ✅ Exported (aggregate helper) |
| `max_len_sq` | `const double` | — | ❌ Not exported |
| `id` | `int **` | — | ❌ Not exported |
| `p` | `double **` | — | ❌ Not exported |
| `co` | `int *` | — | ❌ Not exported |
| `mem` | `int *` | — | ❌ Not exported |
| `ps` | `const int` | — | ❌ Not exported |
| `nx`, `ny`, `nz`, `nxy`, `nxyz` | `const int` | — | ❌ Not exported |
| `boxx`, `boxy`, `boxz`, `xsp`, `ysp`, `zsp` | `const double` | — | ❌ Not exported |
| `mrad` | `double *` | — | ❌ Not exported |
| `walls`, `wep` | `wall **` | — | ❌ Not exported |

### Notes

- **Reference version**: the wrapper links against the installed Voro++ headers in
  `../voro/_install/include`. The `tol`/`max_len_sq` members present there are not
  present in the plain `../voro/src` checkout, so use the installed headers when
  checking coverage.
- **Template methods** are not exported directly; some have specialized lambda
  wrappers for specific types (`compute_cell`, `compute_ghost_cell`,
  `apply_walls`, `find_voronoi_cell`).
- **`add_wall`** is exported only for the concrete wall types `wall_plane`,
  `wall_sphere`, `wall_cylinder`, and `wall_cone`.
- **`draw_domain_*`**: both the `FILE*` and `const char*` overloads are exported.
- **`import`**: all four overloads (including the `particle_order` variants) are
  exported.
- **Loop-based overloads** (`c_loop&` parameter) of `draw_particles`,
  `draw_particles_pov`, `draw_cells_gnuplot`, `draw_cells_pov`, and
  `print_custom` are not exported; use the loop classes separately (see
  `loops_interface_exports.md`).
- **`max_radius`**: `container` uses `radius_mono`, which has no `max_radius`
  member. `__cxxwrap_max_radius` is nevertheless registered and returns the
  hard-coded `default_radius` value `0.5`. For the real member use
  `container_poly` (see `container_poly_interface_exports.md`).
- **`sum_cell_volumes`** returns a `double` (the wrapper was fixed to return the
  value instead of discarding it).
- **`find_voronoi_cell`** returns a `CxxParticleInfo` with `r = 0.5` because the
  C++ signature does not provide the particle radius.
