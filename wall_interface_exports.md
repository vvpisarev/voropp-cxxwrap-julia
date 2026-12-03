# Export Status of the `wall` Classes

This wrapper exposes **one** Julia handle type for every wall: the built-in
`voro::wall_sphere`, `wall_cylinder`, `wall_cone`, `wall_plane`, and the
user-defined `wall_julia` (a `voro::wall` implementation that forwards to Julia
callables). The concrete wall classes are no longer registered as Julia types.

The reference is the installed Voro++ 0.4.6 headers in
`../voro/_install/include`. The **Exported As** column lists the raw CxxWrap
names registered in `src/walls.cpp`.

## Julia type mapping

| C++ type | Julia type |
|----------|------------|
| `voro::wall` (abstract, never instantiated) | `WallImpl` (CxxWrap tag) |
| `std::shared_ptr<voro::wall>` | `CxxWrap.StdLib.SharedPtrAllocated{WallImpl}` |

Every factory below returns `std::shared_ptr<voro::wall>`, so all walls share the
same concrete Julia type. The Julia package aliases it once, after
`@wrapmodule`:

```julia
const Wall = CxxWrap.StdLib.SharedPtrAllocated{WallImpl}
const AbstractWall = Wall   # keeps Tessellation.walls::Vector{AbstractWall} working
```

`SharedPtrAllocated{WallImpl}` is **not** a subtype of `WallImpl` (it is a
`SmartPointer` handle), so `Wall <: AbstractWall` must be expressed with the
alias above rather than an `abstract type`.

`voro::wall` is registered as `WallImpl` so that CxxWrap knows the pointee type;
there is no Julia constructor for it. **Registration order matters**: the
`add_type<wall>("WallImpl")` call must precede every method whose signature
mentions `std::shared_ptr<wall>`. Otherwise CxxWrap takes the smart-pointer
factory path for an unregistered pointee and `@wrapmodule` fails with
`No appropriate factory for type N4voro4wallE`.

## Exported functions

| C++ | Exported As | Status |
|-----|-------------|--------|
| `wall_sphere(xc, yc, zc, r[, id])` | `__cxxwrap_wall_sphere(...)` → `shared_ptr<wall>` | ✅ Exported |
| `wall_cylinder(xc, yc, zc, xa, ya, za, r[, id])` | `__cxxwrap_wall_cylinder(...)` → `shared_ptr<wall>` | ✅ Exported |
| `wall_cone(xc, yc, zc, xa, ya, za, ang[, id])` | `__cxxwrap_wall_cone(...)` → `shared_ptr<wall>` | ✅ Exported |
| `wall_plane(a, b, c, d[, id])` | `__cxxwrap_wall_plane(...)` → `shared_ptr<wall>` | ✅ Exported |
| `wall_julia` (user-defined) | `__cxxwrap_wall_custom(inside, cut, inside_obj, cut_obj, id)` | ✅ Exported (see below) |
| `bool wall::point_inside(double x, double y, double z)` | `__cxxwrap_point_inside(w, x, y, z)` | ✅ Exported (all wall types) |
| `void wall_list::add_wall(wall &w)` | `__cxxwrap_add_wall!(con, w)` | ✅ Exported (container/container_poly) |
| `bool wall_list::point_inside_walls(...)` | `__cxxwrap_point_inside_walls(con, x, y, z)` | ✅ Exported |
| `bool wall_list::apply_walls(c, x, y, z)` | `__cxxwrap_apply_walls!(vc, con, x, y, z)` | ✅ Exported (`voronoicell_neighbor` only) |

The optional `id` defaults to `-99` in Voro++, and wall ids must be non-positive:
the face-id space is shared with particle ids. `__cxxwrap_wall_custom` rejects a
positive id with `std::invalid_argument`; the Julia-side constructor should
validate it as well.

## Custom walls (`wall_julia`)

`wall_julia` re-implements the pure virtual `voro::wall` interface in terms of two
`@safe_cfunction` callables. It requires these C signatures:

```
inside: bool(double x, double y, double z)
cut:    bool(voronoicell_neighbor &c, double x, double y, double z)
```

The callables must return `CxxBool` (not `Bool`) when created with
`@safe_cfunction`; the cell argument is `CxxWrap.CxxRef{VoronoiCell}`. Because
`SafeCFunction` arguments are converted to raw code pointers, the callables are
passed **twice**: once as `SafeCFunction` (the pointer) and once as `Any` (the
owning Julia object, which `wall_julia` roots with `jlcxx::protect_from_gc`). The
rooted objects keep the `Base.CFunction` — and therefore the closure — alive for
the lifetime of the C++ wall.

Julia helper (lives in `VoroPlusPlus.jl`):

```julia
function wall_custom(inside, cut; id::Integer = -99)
    id <= 0 || throw(ArgumentError("wall id must be non-positive"))
    reported = Ref(false)

    inside_w = function (x, y, z)
        try
            CxxBool(inside(x, y, z))
        catch e
            e isa InterruptException && rethrow()
            if !reported[]
                reported[] = true
                @error "custom wall point_inside callback failed; returning false"
            end
            CxxBool(false)
        end
    end

    cut_w = function (vc, x, y, z)
        try
            CxxBool(cut(vc, x, y, z))
        catch e
            e isa InterruptException && rethrow()
            if !reported[]
                reported[] = true
                @error "custom wall cut_cell callback failed; discarding the cell"
            end
            CxxBool(false)
        end
    end

    inside_c = @safe_cfunction($inside_w, CxxBool, (Float64, Float64, Float64))
    cut_c = @safe_cfunction($cut_w, CxxBool,
                            (CxxWrap.CxxRef{VoronoiCell}, Float64, Float64, Float64))
    return __cxxwrap_wall_custom(inside_c, cut_c, inside_c, cut_c, Int32(id))
end
```

The `cut` callback receives the live cell and clips it with the `nplane!`
primitive, using the wall's non-positive id so that neighbor tracking stays
consistent:

```julia
# `nplane!` is the package-level wrapper around __cxxwrap_nplane!; it must be
# exported alongside wall_custom (today only cut_by_particle_position! uses it).
cut(vc, x, y, z) = nplane!(vc, 1.0, 0.0, 0.0, 2.0 * (0.0 - x), Int32(-5))
```

Returning `false` from either callback discards the cell (`cut_cell`) or treats
the point as outside the wall (`point_inside`), which is the fail-closed policy of
the helper above. A user callback that throws outside that wrapper propagates
through the C++ frames (the process survives, but destructors may be skipped);
keep the callbacks exception-safe.

## Lifetime and limitations

- The container stores a raw `wall*` (`wall_list`); it never owns the wall. Keep
  the handle alive for as long as the container is used — in `VoroPlusPlus.jl`
  this is `Tessellation.walls`, which must store the handle itself, never `w[]`.
- `point_inside` is called once per particle (`container::put`,
  `point_inside_walls`) and `cut_cell` once per cell per wall. The
  `@safe_cfunction` path measures ≈3.4 ns per call versus ≈72.7 ns through
  `jlcxx::JuliaFunction`, with no per-call allocation.
- `cut_cell(voronoicell &)` is a no-op returning `true`: the wrapped API only
  computes `voronoicell_neighbor` cells. A custom wall therefore silently does
  not cut a plain `voro::voronoicell`; this is not reachable through the wrapper.
- Voro++ cuts cells with half-spaces, so a custom wall is limited to a convex
  intersection of half-spaces (the built-in sphere/cylinder/cone use the same
  approximation).
- `point_inside` must agree with `cut_cell`; it is also what `put` and
  `point_inside_walls` use to decide whether a point survives.
- The callbacks run in the Julia task that drives the computation. Do not mutate
  the container or call `compute_cell` re-entrantly from inside a callback.
