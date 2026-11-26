# Export Status of `container_periodic_poly` Class Methods

This table shows which public methods from `container_periodic_poly` and its base
classes (`container_periodic_base`, `unitcell`, `voro_base`, `radius_poly`) are
exported to Julia via CxxWrap.jl.

`container_periodic_poly` is a triclinic (fully periodic) container for polydisperse
particles; it is wrapped as the Julia type `ContainerTriclinicPoly`. The reference is
the installed Voro++ 0.4.6 headers in `../voro/_install/include`, which are the
headers this wrapper is built against. The **Exported As** column lists the raw
CxxWrap names registered in `src/wrapper.cpp` and `src/containers.cpp`.

| Method | Signature | Exported As | Status |
|--------|-----------|-------------|--------|
| **Constructor** |
| `container_periodic_poly` | `container_periodic_poly(double bx_, double bxy_, double by_, double bxz_, double byz_, double bz_, int nx_, int ny_, int nz_, int init_mem_)` | `ContainerTriclinicPoly(...)` | ✅ Exported |
| **Geometry / Data Access** |
| `bx`, `bxy`, `by`, `bxz`, `byz`, `bz` | `const double` (from `unitcell`) | `__cxxwrap_bounds(con)` → `CxxBoxBounds` | ✅ Exported (helper; fields are repacked basis vectors) |
| `max_radius` | `double` (from `radius_poly`) | — | ❌ Not exported (no triclinic registration) |
| `ppr` | `double **` (from `radius_poly`) | — | ❌ Not exported |
| `max_len_sq` | `const double` (from `container_periodic_base`) | — | ❌ Not exported |
| `ey`, `ez`, `wy`, `wz`, `oy`, `oz`, `oxyz` | `int` (from `container_periodic_base`) | — | ❌ Not exported |
| `id`, `p`, `co`, `mem`, `img` | `int **`, `double **`, `int *`, `int *`, `char *` (from `container_periodic_base`) | — | ❌ Not exported |
| `init_mem`, `ps` | `const int` (from `container_periodic_base`) | — | ❌ Not exported |
| `unit_voro` | `voronoicell` (from `unitcell`) | — | ❌ Not exported |
| `nx`, `ny`, `nz`, `nxy`, `nxyz` | `const int` (from `voro_base`) | — | ❌ Not exported |
| `boxx`, `boxy`, `boxz`, `xsp`, `ysp`, `zsp` | `const double` (from `voro_base`) | — | ❌ Not exported |
| `mrad` | `double *` (from `voro_base`) | — | ❌ Not exported |
| **Inherited from `container_periodic_base`** |
| `print_all_particles` | `void print_all_particles()` | — | ❌ Not exported (registered for `container_periodic` only) |
| `region_count` | `void region_count()` | — | ❌ Not exported |
| `initialize_voronoicell` | `template<class v_cell> bool initialize_voronoicell(...)` | — | ❌ Not exported |
| `initialize_search` | `void initialize_search(int ci, int cj, int ck, int ijk, int &i, int &j, int &k, int &disp)` | — | ❌ Not exported |
| `frac_pos` | `void frac_pos(double x, double y, double z, double ci, double cj, double ck, double &fx, double &fy, double &fz)` | — | ❌ Not exported |
| `region_index` | `int region_index(int ci, int cj, int ck, int ei, int ej, int ek, double &qx, double &qy, double &qz, int &disp)` | — | ❌ Not exported |
| `create_all_images` | `void create_all_images()` | — | ❌ Not exported |
| `check_compartmentalized` | `void check_compartmentalized()` | — | ❌ Not exported (registered for `container_periodic` only) |
| **Inherited from `unitcell`** |
| `draw_domain_gnuplot` | `void draw_domain_gnuplot(FILE *fp = stdout)` | — | ❌ Not exported |
| `draw_domain_gnuplot` | `void draw_domain_gnuplot(const char *filename)` | — | ❌ Not exported |
| `draw_domain_pov` | `void draw_domain_pov(FILE *fp = stdout)` | — | ❌ Not exported |
| `draw_domain_pov` | `void draw_domain_pov(const char *filename)` | — | ❌ Not exported |
| `intersects_image` | `bool intersects_image(double dx, double dy, double dz, double &vol)` | — | ❌ Not exported |
| `images` | `void images(std::vector<int> &vi, std::vector<double> &vd)` | — | ❌ Not exported |
| **Inherited from `voro_base`** |
| `contains_neighbor` | `bool contains_neighbor(const char *format)` | — | ❌ Not exported |
| **Particle Management** |
| `clear` | `void clear()` | `__cxxwrap_clear!(con)` | ✅ Exported |
| `put` | `void put(int n, double x, double y, double z, double r)` | `__cxxwrap_put!(con, id, x, y, z, r)` | ✅ Exported |
| `put` | `void put(int n, double x, double y, double z, double r, int &ai, int &aj, int &ak)` | — | ❌ Not exported |
| `put` | `void put(particle_order &vo, int n, double x, double y, double z, double r)` | `__cxxwrap_put!(con, ord, id, x, y, z, r)` | ✅ Exported |
| `import` | `void import(FILE *fp = stdin)` | `__cxxwrap_import!(con, fp)` | ✅ Exported |
| `import` | `void import(particle_order &vo, FILE *fp = stdin)` | `__cxxwrap_import!(con, ord, fp)` | ✅ Exported |
| `import` | `void import(const char *filename)` | `__cxxwrap_import!(con, filename)` | ✅ Exported |
| `import` | `void import(particle_order &vo, const char *filename)` | `__cxxwrap_import!(con, ord, filename)` | ✅ Exported |
| `compute_all_cells` | `void compute_all_cells()` | `__cxxwrap_compute_all_cells(con)` | ✅ Exported |
| `sum_cell_volumes` | `double sum_cell_volumes()` | `__cxxwrap_sum_cell_volumes(con)` | ✅ Exported |
| **Cell Computation** |
| `find_voronoi_cell` | `bool find_voronoi_cell(double x, double y, double z, double &rx, double &ry, double &rz, int &pid)` | `__cxxwrap_find_voronoi_cell(con, x, y, z)` → `CxxParticleInfo` | ✅ Exported (lambda; `r` is a dummy `0.5`) |
| `compute_cell` | `template<class v_cell, class c_loop> bool compute_cell(v_cell &c, c_loop &vl)` | `__cxxwrap_compute_cell!(vc, con, cl)` | ✅ Exported (`c_loop_all_periodic` and `c_loop_order_periodic` only) |
| `compute_cell` | `template<class v_cell> bool compute_cell(v_cell &c, int ijk, int q)` | `__cxxwrap_compute_cell!(vc, con, ijk, q)` | ✅ Exported (specific cell type) |
| `compute_ghost_cell` | `template<class v_cell> bool compute_ghost_cell(v_cell &c, double x, double y, double z, double r)` | `__cxxwrap_compute_ghost_cell!(vc, con, x, y, z, r)` | ✅ Exported (specific cell type) |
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

### Notes

- **Triclinic domain**: `__cxxwrap_bounds` is bound to `__cxxwrap_bounds_triclinic`,
  so the returned `CxxBoxBounds` is a repacking of the unit-cell basis vectors:
  `ax←bx`, `ay←bxy`, `az←by`, `bx←bxz`, `by←byz`, `bz←bz`. It is not an
  axis-aligned box.
- **No rectangular-container API**: `container_periodic_poly` has no
  `point_inside`, `point_inside_walls`, `add_wall`, `apply_walls`, or
  `total_particles`.
- **No `draw_domain_*` export**: although `unitcell` provides
  `draw_domain_gnuplot` and `draw_domain_pov`, they are not registered for the
  periodic containers.
- **`max_radius`** exists (via `radius_poly`) but `__cxxwrap_max_radius` is
  registered only for `container` and `container_poly`, so it is not reachable
  for the triclinic types.
- **Service methods** `print_all_particles` and `check_compartmentalized` are
  registered only for `container_periodic`, not for this class.
- **Loop-based overloads** of `draw_particles`, `draw_particles_pov`,
  `draw_cells_gnuplot`, `draw_cells_pov`, and `print_custom` are not exported;
  use `TriclinicContainerIterator` / `TriclinicInsertionOrderIterator` (see
  `loops_interface_exports.md`).
- **`put` overload with block indices** (`int &ai, int &aj, int &ak`) is not
  exported; use the plain `put`/`put(particle_order&, ...)` forms.
- **`find_voronoi_cell`** returns a `CxxParticleInfo` with `r = 0.5` because the
  C++ signature does not provide the particle radius.
