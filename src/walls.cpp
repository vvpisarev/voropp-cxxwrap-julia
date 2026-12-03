#include "jlcxx/functions.hpp"

#include <memory>
#include <stdexcept>

// Wall objects.
//
// Every wall is exported as `std::shared_ptr<voro::wall>`, which CxxWrap maps to a
// single Julia handle type. `voro::wall` itself is registered (as `WallImpl`) so
// that the pointee type is known to CxxWrap; it is abstract and is never
// instantiated. The Julia side aliases
//
//     const Wall = CxxWrap.StdLib.SharedPtrAllocated{WallImpl}
//
// and every factory below returns that same handle type.
//
// `wall_julia` implements the pure virtual `voro::wall` interface by forwarding to
// Julia callables. The callables are passed as `@safe_cfunction` objects, so the
// hot path is a raw C function pointer call (no `jl_call` and no boxing). See
// `export_wall_methods` for the exact contract.

namespace wall_detail
{

/// RAII ownership of a `jlcxx::protect_from_gc` reference.
///
/// The Julia side passes each `SafeCFunction` twice: once as the function-pointer
/// argument (which is converted to a raw code pointer) and once as `Any` so the
/// owning Julia object can be rooted here. Rooting keeps the `Base.CFunction` --
/// and therefore the closure it points to -- alive for as long as the C++ wall
/// object exists.
class julia_gc_root
{
public:
    julia_gc_root() : m_value(nullptr) {}

    explicit julia_gc_root(jl_value_t *value) : m_value(value)
    {
        if (m_value != nullptr)
        {
            jlcxx::protect_from_gc(m_value);
        }
    }

    julia_gc_root(const julia_gc_root &other) : m_value(other.m_value)
    {
        if (m_value != nullptr)
        {
            jlcxx::protect_from_gc(m_value);
        }
    }

    julia_gc_root &operator=(const julia_gc_root &other)
    {
        if (this != &other)
        {
            if (m_value != nullptr)
            {
                jlcxx::unprotect_from_gc(m_value);
            }
            m_value = other.m_value;
            if (m_value != nullptr)
            {
                jlcxx::protect_from_gc(m_value);
            }
        }
        return *this;
    }

    julia_gc_root(julia_gc_root &&) = delete;
    julia_gc_root &operator=(julia_gc_root &&) = delete;

    ~julia_gc_root()
    {
        if (m_value != nullptr)
        {
            jlcxx::unprotect_from_gc(m_value);
        }
    }

    jl_value_t *get() const { return m_value; }

private:
    jl_value_t *m_value;
};

} // namespace wall_detail

/** \brief Wall whose shape and cutting rules are supplied by Julia callables.
 *
 * `point_inside` calls the `inside` callback and `cut_cell(voronoicell_neighbor&)`
 * calls the `cut` callback. Both callbacks are created on the Julia side with
 * `@safe_cfunction`, must return `CxxBool`, and must match these C signatures:
 *
 *     inside: bool(double x, double y, double z)
 *     cut:    bool(voronoicell_neighbor &, double x, double y, double z)
 *
 * The `cut` callback receives the live cell as `CxxWrap.CxxRef{VoronoiCell}` and is
 * expected to clip it with `nplane!` (using this wall's non-positive id) for each
 * half-space that bounds the wall. Returning `false` discards the cell, matching
 * `voro::wall::cut_cell`.
 *
 * `cut_cell(voronoicell&)` is a no-op returning `true`: the wrapper only ever
 * computes neighbour-tracking cells (`voronoicell_neighbor`).
 */
struct wall_julia : public voro::wall
{
    using inside_t = bool (*)(double, double, double);
    using cut_t = bool (*)(voro::voronoicell_neighbor &, double, double, double);

    wall_julia(jlcxx::SafeCFunction inside, jlcxx::SafeCFunction cut,
               jl_value_t *inside_obj, jl_value_t *cut_obj, int id)
        : inside_fn(jlcxx::make_function_pointer<bool(double, double, double)>(inside)),
          cut_fn(jlcxx::make_function_pointer<bool(voro::voronoicell_neighbor &, double, double, double)>(cut)),
          inside_root(inside_obj),
          cut_root(cut_obj),
          w_id(id)
    {
    }

    bool point_inside(double x, double y, double z) override
    {
        return inside_fn(x, y, z);
    }

    bool cut_cell(voro::voronoicell &, double, double, double) override
    {
        return true;
    }

    bool cut_cell(voro::voronoicell_neighbor &c, double x, double y, double z) override
    {
        return cut_fn(c, x, y, z);
    }

private:
    inside_t inside_fn;
    cut_t cut_fn;
    wall_detail::julia_gc_root inside_root;
    wall_detail::julia_gc_root cut_root;

public:
    int w_id;
};

void export_wall_methods(jlcxx::Module &mod)
{
    using namespace voro;

    // Built-in walls. These used to be Julia constructors of the individual
    // `WallSphere`/`WallCylinder`/`WallCone`/`WallPlane` types; now every wall is
    // the single `shared_ptr<wall>` handle, so they are exported as factories.
    mod.method(
        "__cxxwrap_wall_sphere",
        [](double xc, double yc, double zc, double r) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_sphere>(xc, yc, zc, r));
        });

    mod.method(
        "__cxxwrap_wall_sphere",
        [](double xc, double yc, double zc, double r, int w_id) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_sphere>(xc, yc, zc, r, w_id));
        });

    mod.method(
        "__cxxwrap_wall_cylinder",
        [](double xc, double yc, double zc, double xa, double ya, double za, double r) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_cylinder>(xc, yc, zc, xa, ya, za, r));
        });

    mod.method(
        "__cxxwrap_wall_cylinder",
        [](double xc, double yc, double zc, double xa, double ya, double za, double r, int w_id) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_cylinder>(xc, yc, zc, xa, ya, za, r, w_id));
        });

    mod.method(
        "__cxxwrap_wall_cone",
        [](double xc, double yc, double zc, double xa, double ya, double za, double ang) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_cone>(xc, yc, zc, xa, ya, za, ang));
        });

    mod.method(
        "__cxxwrap_wall_cone",
        [](double xc, double yc, double zc, double xa, double ya, double za, double ang, int w_id) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_cone>(xc, yc, zc, xa, ya, za, ang, w_id));
        });

    mod.method(
        "__cxxwrap_wall_plane",
        [](double a, double b, double c, double d) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_plane>(a, b, c, d));
        });

    mod.method(
        "__cxxwrap_wall_plane",
        [](double a, double b, double c, double d, int w_id) -> std::shared_ptr<wall>
        {
            return std::shared_ptr<wall>(std::make_shared<wall_plane>(a, b, c, d, w_id));
        });

    // User-defined wall. `inside` and `cut` are `SafeCFunction` objects; the same
    // objects are passed again as `Any` so their lifetime can be rooted in C++.
    mod.method(
        "__cxxwrap_wall_custom",
        [](jlcxx::SafeCFunction inside, jlcxx::SafeCFunction cut,
           jl_value_t *inside_obj, jl_value_t *cut_obj, int w_id) -> std::shared_ptr<wall>
        {
            if (w_id > 0)
            {
                throw std::invalid_argument(
                    "wall id must be non-positive: Voro++ shares the face-id space between "
                    "particles and walls");
            }
            const jl_datatype_t *safe_cfunction_type = jlcxx::julia_type<jlcxx::SafeCFunction>();
            if (!jl_typeis(inside_obj, (jl_value_t *)safe_cfunction_type) ||
                !jl_typeis(cut_obj, (jl_value_t *)safe_cfunction_type))
            {
                throw std::invalid_argument(
                    "__cxxwrap_wall_custom expects the SafeCFunction objects as its third and "
                    "fourth arguments");
            }
            return std::shared_ptr<wall>(
                std::make_shared<wall_julia>(inside, cut, inside_obj, cut_obj, w_id));
        });

    mod.method(
        "__cxxwrap_point_inside",
        [](std::shared_ptr<wall> w, double x, double y, double z)
        {
            return w->point_inside(x, y, z);
        });
}
