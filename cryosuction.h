#pragma once

#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <utility>
namespace cryosuction
{
    using namespace dealii;

    struct Parameters
    {
        // Physics
        double T = 1.0;   // undercooling 𝒯: Φ = 1 + 𝒯 on the ice surface
        double rho = 1.1; // ρ_l / ρ_s

        // Geometry (octant spherical shell)
        double inner_radius = 1.0; // ice radius, "a"
        double outer_radius = 6.0; // external border, "L"
        unsigned int n_global_refinements = 3;

        // Time
        double time_step = 0.01;
        double end_time = 1.0;
        double theta = 1.0; // 1 = Euler, 0.5 = Crank-Nicolson

        // Output
        unsigned int output_interval = 5;

        std::vector<double> profile_times = {0.1, 0.25, 0.5, 1.0};
    };

    // ------------------------------------------------------------------
    // Etapa 1: difusión de Φ alrededor de una esfera de hielo FIJA.
    //     dΦ/dt = ΔΦ  en  a < r < L
    //     Φ = 1 + 𝒯 en r = a (id 0),   Φ = 1 en r = L (id 1)
    //     Neumann cero en los planos de simetría (ids 2, 3, 4)
    // ------------------------------------------------------------------
    template <int dim>
    class CryosuctionProblem
    {
    public:
        explicit CryosuctionProblem(const Parameters &parameters = Parameters());
        void run();

    private:
        void make_grid();
        void check_boundary_ids() const;
        void setup_system();
        void assemble_time_step();
        void solve_time_step();
        void output_results() const;
        void compute_error() const;
        double compute_consistent_flux() const;

        void init_results_files() const;
        void write_profile_data() const;

        std::pair<double, double> compute_boundary_flux_and_area() const;
        void report_growth_rate() const;

        static constexpr unsigned int fe_degree = 2;
        static constexpr types::boundary_id ice_boundary_id = 0;
        static constexpr types::boundary_id outer_boundary_id = 1;

        const Parameters prm;

        Triangulation<dim> triangulation;
        const FE_Q<dim> fe;
        DoFHandler<dim> dof_handler;
        MappingQ<dim> mapping;

        AffineConstraints<double> constraints;

        SparsityPattern sparsity_pattern;
        SparseMatrix<double> mass_matrix;
        SparseMatrix<double> laplace_matrix;
        SparseMatrix<double> system_matrix;

        Vector<double> solution;
        Vector<double> old_solution;
        Vector<double> system_rhs;

        double time;
        unsigned int timestep_number;
    };
} // namespace cryosuction