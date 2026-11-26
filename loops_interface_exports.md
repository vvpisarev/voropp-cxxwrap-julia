# Export Status of Loop (Iterator) Classes

This table shows which public methods from the Voro++ loop classes are exported to
Julia via CxxWrap.jl.

The loop hierarchy is `c_loop_base` → `c_loop_all`, `c_loop_subset`, `c_loop_order`,
`c_loop_all_periodic`, and `c_loop_order_periodic`. The reference is the installed
Voro++ 0.4.6 headers in `../voro/_install/include`, which are the headers this
wrapper is built against. The **Exported As** column lists the raw CxxWrap names
registered in `src/wrapper.cpp` and `src/loops.cpp`.

Julia type names:

| C++ class | Julia type | Container types |
|-----------|------------|-----------------|
| `c_loop_all` | `ContainerIterator` | `container`, `container_poly` |
| `c_loop_subset` | `ContainerSubsetIterator` | `container`, `container_poly` |
| `c_loop_order` | `InsertionOrderIterator` | `container`, `container_poly` |
| `c_loop_all_periodic` | `TriclinicContainerIterator` | `container_periodic`, `container_periodic_poly` |
| `c_loop_order_periodic` | `TriclinicInsertionOrderIterator` | `container_periodic`, `container_periodic_poly` |
| `particle_order` | `InsertionOrder` | ordering helper |

## Constructors

| Class | Signature | Exported As | Status |
|-------|-----------|-------------|--------|
| `c_loop_all` | `template<class c_class> c_loop_all(c_class &con)` | `ContainerIterator(con)` | ✅ Exported (`container`, `container_poly`) |
| `c_loop_subset` | `template<class c_class> c_loop_subset(c_class &con)` | `ContainerSubsetIterator(con)` | ✅ Exported (`container`, `container_poly`) |
| `c_loop_order` | `template<class c_class> c_loop_order(c_class &con, particle_order &vo)` | `InsertionOrderIterator(con, ord)` | ✅ Exported (`container`, `container_poly`) |
| `c_loop_all_periodic` | `template<class c_class> c_loop_all_periodic(c_class &con)` | `TriclinicContainerIterator(con)` | ✅ Exported (`container_periodic`, `container_periodic_poly`) |
| `c_loop_order_periodic` | `template<class c_class> c_loop_order_periodic(c_class &con, particle_order &vo)` | `TriclinicInsertionOrderIterator(con, ord)` | ✅ Exported (`container_periodic`, `container_periodic_poly`) |
| `particle_order` | `particle_order(int init_size = init_ordering_size)` | `InsertionOrder()` | ✅ Exported (default constructor only) |

## Common Methods (from `c_loop_base`)

| Method | Signature | Exported As | Status |
|--------|-----------|-------------|--------|
| `pos` | `void pos(double &x, double &y, double &z)` | `__cxxwrap_pos(cl)` → `CxxVec3D` | ✅ Exported (all loop types) |
| `pos` | `void pos(int &pid, double &x, double &y, double &z, double &r)` | `__cxxwrap_particle_info(cl)` → `CxxParticleInfo` | ✅ Exported (all loop types) |
| `x` | `double x()` | — | ❌ Not exported (use `__cxxwrap_pos`) |
| `y` | `double y()` | — | ❌ Not exported (use `__cxxwrap_pos`) |
| `z` | `double z()` | — | ❌ Not exported (use `__cxxwrap_pos`) |
| `pid` | `int pid()` | — | ❌ Not exported (use `__cxxwrap_particle_info`) |

## Iteration Methods

| Class | Method | Signature | Exported As | Status |
|-------|--------|-----------|-------------|--------|
| `c_loop_all` | `start` | `bool start()` | `__cxxwrap_start!(cl)` | ✅ Exported |
| `c_loop_all` | `inc` | `bool inc()` | `__cxxwrap_inc!(cl)` | ✅ Exported |
| `c_loop_subset` | `start` | `bool start()` | `__cxxwrap_start!(cl)` | ✅ Exported |
| `c_loop_subset` | `inc` | `bool inc()` | `__cxxwrap_inc!(cl)` | ✅ Exported |
| `c_loop_order` | `start` | `bool start()` | `__cxxwrap_start!(cl)` | ✅ Exported |
| `c_loop_order` | `inc` | `bool inc()` | `__cxxwrap_inc!(cl)` | ✅ Exported |
| `c_loop_all_periodic` | `start` | `bool start()` | `__cxxwrap_start!(cl)` | ✅ Exported |
| `c_loop_all_periodic` | `inc` | `bool inc()` | `__cxxwrap_inc!(cl)` | ✅ Exported |
| `c_loop_order_periodic` | `start` | `bool start()` | `__cxxwrap_start!(cl)` | ✅ Exported |
| `c_loop_order_periodic` | `inc` | `bool inc()` | `__cxxwrap_inc!(cl)` | ✅ Exported |

## `c_loop_subset` Setup

| Method | Signature | Exported As | Status |
|--------|-----------|-------------|--------|
| `setup_sphere` | `void setup_sphere(double vx, double vy, double vz, double r, bool bounds_test = true)` | `__cxxwrap_setup_sphere!(cl, vx, vy, vz, r, bounds_test)` | ✅ Exported |
| `setup_box` | `void setup_box(double xmin, double xmax, double ymin, double ymax, double zmin, double zmax, bool bounds_test = true)` | `__cxxwrap_setup_box!(cl, xmin, xmax, ymin, ymax, zmin, zmax, bounds_test)` | ✅ Exported |
| `setup_intbox` | `void setup_intbox(int ai_, int bi_, int aj_, int bj_, int ak_, int bk_)` | — | ❌ Not exported |

## Loop State Access

The current block/particle indices are public data members of `c_loop_base`. They are
exposed as a `CxxLoopIndices` struct rather than as individual getters/setters.

| Member | Type | Exported As | Status |
|--------|------|-------------|--------|
| `i` | `int` | `__cxxwrap_loop_state(cl)` → `CxxLoopIndices.i` | ✅ Exported |
| `j` | `int` | `__cxxwrap_loop_state(cl)` → `CxxLoopIndices.j` | ✅ Exported |
| `k` | `int` | `__cxxwrap_loop_state(cl)` → `CxxLoopIndices.k` | ✅ Exported |
| `ijk` | `int` | `__cxxwrap_loop_state(cl)` → `CxxLoopIndices.ijk` | ✅ Exported |
| `q` | `int` | `__cxxwrap_loop_state(cl)` → `CxxLoopIndices.q` | ✅ Exported |
| `i`, `j`, `k`, `ijk`, `q` | `int` | `__cxxwrap_restore_loop_state(cl, i, j, k, ijk, q)` | ✅ Exported (setter) |
| `nx`, `ny`, `nz`, `nxy`, `nxyz`, `ps` | `const int` | — | ❌ Not exported |
| `p` | `double **` | — | ❌ Not exported |
| `id` | `int **` | — | ❌ Not exported |
| `co` | `int *` | — | ❌ Not exported |
| `mode` | `c_loop_subset_mode` (`c_loop_subset` only) | — | ❌ Not exported |
| `vo` | `particle_order &` (`c_loop_order`/`c_loop_order_periodic`) | — | ❌ Not exported |
| `cp`, `op` | `int *` (`c_loop_order`/`c_loop_order_periodic`) | — | ❌ Not exported |

`__cxxwrap_loop_state` and `__cxxwrap_restore_loop_state` are registered for all five
loop classes. They are used by the Julia side to implement resumable iteration.

## `particle_order` (Julia: `InsertionOrder`)

| Method | Signature | Exported As | Status |
|--------|-----------|-------------|--------|
| `particle_order` | `particle_order(int init_size = init_ordering_size)` | `InsertionOrder()` | ✅ Exported |
| `add` | `void add(int ijk, int q)` | — | ❌ Not exported |
| `o` | `int *` | — | ❌ Not exported |
| `op` | `int *` | — | ❌ Not exported |
| `size` | `int` | — | ❌ Not exported |

### Notes

- **`c_loop_subset`** is only usable with rectangular containers (`container`,
  `container_poly`); the periodic loop classes are required for the triclinic
  containers.
- **`setup_intbox`** is not exported; use `setup_box` with floating-point bounds.
- **`x()`, `y()`, `z()`, and `pid()`** are not exported individually; use
  `__cxxwrap_pos` / `__cxxwrap_particle_info`, which return mapped structs.
- **`next_block`** (in `c_loop_all`, `c_loop_all_periodic`, and `c_loop_subset`) is
  private and therefore not part of the export surface.
- **`particle_order::add`** is not exported; the ordering is filled implicitly by
  `__cxxwrap_put!(con, ord, ...)` and `__cxxwrap_import!(con, ord, ...)`.
- The loop-state functions are registered for `c_loop_all`, `c_loop_order`,
  `c_loop_subset`, `c_loop_all_periodic`, and `c_loop_order_periodic`.
