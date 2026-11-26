# Export Status of `voronoicell_neighbor` Class Methods

This table shows which public methods from `voronoicell_neighbor` and its base class
`voronoicell_base` are exported to Julia via CxxWrap.jl.

The reference is the installed Voro++ 0.4.6 headers in
`../voro/_install/include`, which are the headers this wrapper is built against.
The **Exported As** column lists the raw CxxWrap names registered in
`src/wrapper.cpp` and `src/cell.cpp`.

| Method | Signature | Exported As | Status |
|--------|-----------|-------------|--------|
| **Constructors/Destructor** |
| `voronoicell_neighbor` | `voronoicell_neighbor()` | `VoronoiCell()` | ✅ Exported |
| `voronoicell_neighbor` | `voronoicell_neighbor(double max_len_sq_)` | `VoronoiCell(max_len_sq)` | ✅ Exported |
| `voronoicell_neighbor` | `template<class c_class> voronoicell_neighbor(c_class &con)` | `VoronoiCell(con::Container)` / `VoronoiCell(con::ContainerPoly)` | ✅ Exported (`container` and `container_poly` only) |
| `voronoicell_neighbor` | `template<class c_class> voronoicell_neighbor(c_class &con)` | — | ❌ Not exported for `container_periodic` / `container_periodic_poly` |
| **Assignment** |
| `operator=` | `void operator=(voronoicell &c)` | — | ❌ Not exported |
| `operator=` | `void operator=(voronoicell_neighbor &c)` | `__cxxwrap_copyto!(dest, src)` | ✅ Exported (lambda) |
| **Plane Cutting (with neighbor tracking)** |
| `nplane` | `bool nplane(double x, double y, double z, double rsq, int p_id)` | `__cxxwrap_nplane!(vc, x, y, z, rsq, p_id)` | ✅ Exported |
| `nplane` | `bool nplane(double x, double y, double z, int p_id)` | `__cxxwrap_nplane!(vc, x, y, z, p_id)` | ✅ Exported |
| `plane` | `bool plane(double x, double y, double z, double rsq)` | `__cxxwrap_plane!(vc, x, y, z, rsq)` | ✅ Exported |
| `plane` | `bool plane(double x, double y, double z)` | `__cxxwrap_plane!(vc, x, y, z)` | ✅ Exported |
| **Initialization** |
| `init` | `void init(double xmin, double xmax, double ymin, double ymax, double zmin, double zmax)` | `__cxxwrap_init!(vc, xmin, xmax, ymin, ymax, zmin, zmax)` | ✅ Exported |
| `init_octahedron` | `void init_octahedron(double l)` | `__cxxwrap_init_octahedron!(vc, l)` | ✅ Exported |
| `init_tetrahedron` | `void init_tetrahedron(double x0, double y0, double z0, double x1, double y1, double z1, double x2, double y2, double z2, double x3, double y3, double z3)` | `__cxxwrap_init_tetrahedron!(vc, ...)` | ✅ Exported |
| **Translation** |
| `translate` | `void translate(double x, double y, double z)` | `__cxxwrap_translate!(vc, x, y, z)` | ✅ Exported |
| **Output (POV-Ray)** |
| `draw_pov` | `void draw_pov(double x, double y, double z, FILE *fp = stdout)` | `__cxxwrap_draw_pov(fp, vc, x, y, z)` | ✅ Exported |
| `draw_pov` | `void draw_pov(double x, double y, double z, const char *filename)` | `__cxxwrap_draw_pov(filename, vc, x, y, z)` | ✅ Exported |
| `draw_pov_mesh` | `void draw_pov_mesh(double x, double y, double z, FILE *fp = stdout)` | `__cxxwrap_draw_pov_mesh(fp, vc, x, y, z)` | ✅ Exported |
| `draw_pov_mesh` | `void draw_pov_mesh(double x, double y, double z, const char *filename)` | `__cxxwrap_draw_pov_mesh(filename, vc, x, y, z)` | ✅ Exported |
| **Output (Gnuplot)** |
| `draw_gnuplot` | `void draw_gnuplot(double x, double y, double z, FILE *fp = stdout)` | `__cxxwrap_draw_gnuplot(fp, vc, x, y, z)` | ✅ Exported |
| `draw_gnuplot` | `void draw_gnuplot(double x, double y, double z, const char *filename)` | `__cxxwrap_draw_gnuplot(filename, vc, x, y, z)` | ✅ Exported |
| **Geometric Properties** |
| `volume` | `double volume()` | `__cxxwrap_volume(vc)` | ✅ Exported |
| `max_radius_squared` | `double max_radius_squared()` | `__cxxwrap_max_radius_squared(vc)` | ✅ Exported |
| `total_edge_distance` | `double total_edge_distance()` | `__cxxwrap_total_edge_distance(vc)` | ✅ Exported |
| `surface_area` | `double surface_area()` | `__cxxwrap_surface_area(vc)` | ✅ Exported |
| `centroid` | `void centroid(double &cx, double &cy, double &cz)` | `__cxxwrap_centroid(vc)` → `CxxVec3D` | ✅ Exported (lambda) |
| `number_of_faces` | `int number_of_faces()` | `__cxxwrap_number_of_faces(vc)` | ✅ Exported |
| `number_of_edges` | `int number_of_edges()` | `__cxxwrap_number_of_edges(vc)` | ✅ Exported |
| **Vertex Information** |
| `vertex_orders` | `void vertex_orders(std::vector<int> &v)` | `__cxxwrap_vertex_orders!(v, vc)` | ✅ Exported (lambda) |
| `output_vertex_orders` | `void output_vertex_orders(FILE *fp = stdout)` | — | ❌ Not exported |
| `vertices` | `void vertices(std::vector<double> &v)` | `__cxxwrap_vertices!(v, vc)` | ✅ Exported (lambda) |
| `vertices` | `void vertices(double x, double y, double z, std::vector<double> &v)` | `__cxxwrap_vertices!(v, vc, x, y, z)` | ✅ Exported (lambda) |
| `output_vertices` | `void output_vertices(FILE *fp = stdout)` | — | ❌ Not exported |
| `output_vertices` | `void output_vertices(double x, double y, double z, FILE *fp = stdout)` | — | ❌ Not exported |
| **Face Information** |
| `solid_angles` | `void solid_angles(std::vector<double> &v)` | — | ❌ Not exported |
| `output_solid_angles` | `void output_solid_angles(FILE *fp = stdout)` | — | ❌ Not exported |
| `face_areas` | `void face_areas(std::vector<double> &v)` | `__cxxwrap_face_areas!(v, vc)` | ✅ Exported (lambda) |
| `output_face_areas` | `void output_face_areas(FILE *fp = stdout)` | — | ❌ Not exported |
| `minkowski` | `void minkowski(double r, double &ar, double &vo)` | — | ❌ Not exported |
| `face_orders` | `void face_orders(std::vector<int> &v)` | `__cxxwrap_face_orders!(v, vc)` | ✅ Exported (lambda) |
| `output_face_orders` | `void output_face_orders(FILE *fp = stdout)` | — | ❌ Not exported |
| `face_freq_table` | `void face_freq_table(std::vector<int> &v)` | `__cxxwrap_face_freq_table!(v, vc)` | ✅ Exported (lambda) |
| `output_face_freq_table` | `void output_face_freq_table(FILE *fp = stdout)` | — | ❌ Not exported |
| `face_vertices` | `void face_vertices(std::vector<int> &v)` | `__cxxwrap_face_vertices!(v, vc)` | ✅ Exported (lambda) |
| `output_face_vertices` | `void output_face_vertices(FILE *fp = stdout)` | — | ❌ Not exported |
| `face_perimeters` | `void face_perimeters(std::vector<double> &v)` | `__cxxwrap_face_perimeters!(v, vc)` | ✅ Exported (lambda) |
| `output_face_perimeters` | `void output_face_perimeters(FILE *fp = stdout)` | — | ❌ Not exported |
| **Normal Vectors** |
| `normals` | `void normals(std::vector<double> &v)` | `__cxxwrap_normals!(v, vc)` | ✅ Exported (lambda) |
| `output_normals` | `void output_normals(FILE *fp = stdout)` | — | ❌ Not exported |
| **Custom Output** |
| `output_custom` | `void output_custom(const char *format, FILE *fp = stdout)` | — | ❌ Not exported |
| `output_custom` | `void output_custom(const char *format, int i, double x, double y, double z, double r, FILE *fp = stdout)` | — | ❌ Not exported |
| **Plane Intersection** |
| `plane_intersects` | `bool plane_intersects(double x, double y, double z, double rsq)` | `__cxxwrap_plane_intersects(vc, x, y, z, rsq)` | ✅ Exported |
| `plane_intersects_guess` | `bool plane_intersects_guess(double x, double y, double z, double rsq)` | `__cxxwrap_plane_intersects_guess(vc, x, y, z, rsq)` | ✅ Exported |
| **Neighbor Information** |
| `neighbors` | `virtual void neighbors(std::vector<int> &v)` | `__cxxwrap_neighbors!(v, vc)` | ✅ Exported (lambda) |
| `output_neighbors` | `virtual void output_neighbors(FILE *fp = stdout)` | — | ❌ Not exported |
| `print_edges_neighbors` | `virtual void print_edges_neighbors(int i)` | `__cxxwrap_print_edges_neighbors(vc, i)` | ✅ Exported |
| **Diagnostics / Utilities** |
| `construct_relations` | `void construct_relations()` | `__cxxwrap_construct_relations!(vc)` | ✅ Exported |
| `check_relations` | `void check_relations()` | `__cxxwrap_check_relations(vc)` | ✅ Exported |
| `check_duplicates` | `void check_duplicates()` | `__cxxwrap_check_duplicates(vc)` | ✅ Exported |
| `check_facets` | `void check_facets()` | `__cxxwrap_check_facets(vc)` | ✅ Exported |
| `print_edges` | `void print_edges()` | `__cxxwrap_print_edges(vc)` | ✅ Exported |
| `cycle_up` | `inline int cycle_up(int a, int p)` | `__cxxwrap_cycle_up(vc, a, p)` | ✅ Exported |
| `cycle_down` | `inline int cycle_down(int a, int p)` | `__cxxwrap_cycle_down(vc, a, p)` | ✅ Exported |

## Public Data Members

| Member | Type | Exported As | Status |
|--------|------|-------------|--------|
| `current_vertices` | `int` | `__cxxwrap_current_vertices(vc)` | ✅ Exported |
| `current_vertex_order` | `int` | — | ❌ Not exported |
| `current_delete_size` | `int` | — | ❌ Not exported |
| `current_delete2_size` | `int` | — | ❌ Not exported |
| `current_xsearch_size` | `int` | — | ❌ Not exported |
| `p` | `int` | `__cxxwrap_p(vc)` | ✅ Exported |
| `up` | `int` | `__cxxwrap_up(vc)` | ✅ Exported |
| `ed` | `int **` | `__cxxwrap_ed(vc)` | ✅ Exported |
| `nu` | `int *` | `__cxxwrap_nu(vc)` | ✅ Exported |
| `mask` | `unsigned int *` | — | ❌ Not exported |
| `pts` | `double *` | `__cxxwrap_pts(vc)` | ✅ Exported |
| `tol` | `double` | `__cxxwrap_tol(vc)` | ✅ Exported |
| `tol_cu` | `double` | — | ❌ Not exported |
| `big_tol` | `double` | — | ❌ Not exported |
| `mne` | `int **` | `__cxxwrap_mne(vc)` | ✅ Exported |
| `ne` | `int **` | `__cxxwrap_ne(vc)` | ✅ Exported |

### Notes

- **Reference version**: the wrapper links against the installed Voro++ headers in
  `../voro/_install/include`. Those headers contain `tol`, `tol_cu`, `big_tol`,
  `mask`, `current_xsearch_size`, `solid_angles`, and `minkowski`, which are not
  present in the plain `../voro/src` checkout.
- **`output_*` methods** taking `FILE*` parameters are generally not exported; use
  the vector-based alternatives (e.g. `__cxxwrap_face_areas!`,
  `__cxxwrap_vertices!`, `__cxxwrap_normals!`).
- **`plane` methods** are exported now (`__cxxwrap_plane!`) and are equivalent to
  `nplane` with `p_id = 0`.
- **`plane_intersects_guess`** is exported now
  (`__cxxwrap_plane_intersects_guess`).
- **Data members** are accessed through getter functions rather than direct
  access. `ed[i][j]` has no dedicated getter; use the `int **` returned by
  `__cxxwrap_ed` (the Julia package reinterprets it to `Ptr{Ptr{Int32}}`).
- **`tol`** is exported, but `tol_cu` and `big_tol` are not.
- **`current_vertex_order`**, the delete-stack sizes, `current_xsearch_size`, and
  `mask` are not exported.
- **`solid_angles`** and `minkowski` are not exported.
- **`operator=(voronoicell &c)`** is not exported; only the
  `voronoicell_neighbor` copy is available (`__cxxwrap_copyto!`).
- **Cell constructors from triclinic containers** (`container_periodic` and
  `container_periodic_poly`) are not registered; use `VoronoiCell(max_len_sq)`
  with a suitable value instead.
- **Diagnostics**: `construct_relations`, `check_relations`, `check_duplicates`,
  `check_facets`, `print_edges`, and `print_edges_neighbors` are exported.
