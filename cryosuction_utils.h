#pragma once

#include <deal.II/base/function.h>
#include <deal.II/base/point.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/tria.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>

namespace cryosuction
{
    using namespace dealii;

    // ------------------------------------------------------------------
    // Solución exacta de la Etapa 1 (esfera fija de radio a, dominio infinito):
    //     Φ(r,t) = 1 + 𝒯 (a/r) erfc( (r - a) / (2 sqrt(t)) )      con D = 1
    // Solo es válida en 3D y para t > 0.
    // ------------------------------------------------------------------
    template <int dim>
    class ExactSolution : public Function<dim>
    {
    public:
        ExactSolution(const double T_, const double a_, const double t)
            : Function<dim>(1, t), T(T_), a(a_)
        {
            static_assert(dim == 3, "ExactSolution está definida solo para dim = 3");
        }

        virtual double value(const Point<dim> &p,
                             const unsigned int /*component*/ = 0) const override
        {
            const double r = p.norm();
            const double t = this->get_time();
            return 1 + (T * (a / r) * std::erfc((r - a) / (2.0 * std::sqrt(t))));
        }

    private:
        const double T;
        const double a;
    };

    template <int dim>
    void print_mesh_info(const Triangulation<dim> &triangulation,
                         const std::string &filename)
    {
        std::cout << "Mesh info:" << std::endl
                  << " dimension: " << dim << std::endl
                  << " no. of cells: " << triangulation.n_active_cells() << std::endl;

        std::map<types::boundary_id, unsigned int> boundary_count;
        for (const auto &face : triangulation.active_face_iterators())
            if (face->at_boundary())
                boundary_count[face->boundary_id()]++;

        std::cout << " boundary indicators: ";
        for (const auto &pair : boundary_count)
            std::cout << pair.first << '(' << pair.second << " times) ";
        std::cout << std::endl;

        std::ofstream out(filename);
        GridOut grid_out;
        grid_out.write_vtu(triangulation, out);
        std::cout << " written to " << filename << std::endl
                  << std::endl;
    }
} // namespace cryosuction