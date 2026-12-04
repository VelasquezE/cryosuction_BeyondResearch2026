#include "cryosuction.h"
#include "cryosuction_utils.h"

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/manifold_lib.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/matrix_creator.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/vector_tools.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/base/numbers.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>

namespace cryosuction
{
    template <int dim>
    CryosuctionProblem<dim>::CryosuctionProblem(const Parameters &parameters)
        : prm(parameters),
          fe(fe_degree),
          dof_handler(triangulation),
          mapping(fe_degree),
          time(0.0),
          timestep_number(0)
    {
    }

    // ----------------------------------------------------------------------
    // Mesh: octante de un cascarón esférico a < r < L, con simetría
    // esférica (SphericalManifold) para que el refinamiento siga la esfera.
    // -----------------------------------------------------------------------

    template <int dim>
    void CryosuctionProblem<dim>::make_grid()
    {
        GridGenerator::quarter_hyper_shell(triangulation,
                                           Point<dim>(), // centro en el origen
                                           prm.inner_radius,
                                           prm.outer_radius,
                                           /*n_cells=*/0,
                                           /*colorize=*/true);

        triangulation.set_all_manifold_ids(0);
        triangulation.set_manifold(0, SphericalManifold<dim>());

        triangulation.refine_global(prm.n_global_refinements);

        print_mesh_info(triangulation, "grid.vtu");
        check_boundary_ids();
    }

    // Verifying that id 0 matches the inner sphere and id 1 the outer sphere
    template <int dim>
    void CryosuctionProblem<dim>::check_boundary_ids() const
    {
        const double tol = 1e-8;
        for (const auto &cell : triangulation.active_cell_iterators())
            for (const auto &face : cell->face_iterators())
                if (face->at_boundary())
                {
                    const auto id = face->boundary_id();
                    if (id != ice_boundary_id && id != outer_boundary_id)
                        continue;
                    const double R =
                        (id == ice_boundary_id) ? prm.inner_radius : prm.outer_radius;
                    for (unsigned int v = 0; v < face->n_vertices(); ++v)
                        AssertThrow(std::abs(face->vertex(v).norm() - R) < tol * R,
                                    ExcMessage(
                                        "Los ids de frontera no son los esperados "
                                        "(0 = esfera interior, 1 = exterior). "
                                        "Revisa la salida de print_mesh_info."));
                }
    }

    template <int dim>
    void CryosuctionProblem<dim>::setup_system()
    {
        dof_handler.distribute_dofs(fe);

        std::cout << "Number of active cells: " << triangulation.n_active_cells()
                  << std::endl
                  << "Number of degrees of freedom: " << dof_handler.n_dofs()
                  << std::endl;

        // Sin refinamiento adaptativo no hay hanging nodes; se deja el objeto
        // para cuando se vuelva a usar adaptatividad.
        constraints.clear();
        DoFTools::make_hanging_node_constraints(dof_handler, constraints);
        constraints.close();

        DynamicSparsityPattern dsp(dof_handler.n_dofs());
        DoFTools::make_sparsity_pattern(dof_handler,
                                        dsp,
                                        constraints,
                                        /*keep_constrained_dofs=*/true);
        sparsity_pattern.copy_from(dsp);

        mass_matrix.reinit(sparsity_pattern);
        laplace_matrix.reinit(sparsity_pattern);
        system_matrix.reinit(sparsity_pattern);

        // Matrices constantes: la malla no cambia en la Etapa 1.
        MatrixCreator::create_mass_matrix(mapping,
                                          dof_handler,
                                          QGauss<dim>(fe.degree + 1),
                                          mass_matrix);
        MatrixCreator::create_laplace_matrix(mapping,
                                             dof_handler,
                                             QGauss<dim>(fe.degree + 1),
                                             laplace_matrix);

        solution.reinit(dof_handler.n_dofs());
        old_solution.reinit(dof_handler.n_dofs());
        system_rhs.reinit(dof_handler.n_dofs());
    }

    // ------------------------------------------------------------------
    // Un paso de tiempo (esquema theta):
    //   (M + theta dt L) u^{n+1} = (M - (1-theta) dt L) u^n
    // más las condiciones de Dirichlet en las dos esferas.
    // ------------------------------------------------------------------
    template <int dim>
    void CryosuctionProblem<dim>::assemble_time_step()
    {
        Vector<double> tmp(solution.size());

        mass_matrix.vmult(system_rhs, old_solution);
        laplace_matrix.vmult(tmp, old_solution);
        system_rhs.add(-(1.0 - prm.theta) * prm.time_step, tmp);

        system_matrix.copy_from(mass_matrix);
        system_matrix.add(prm.theta * prm.time_step, laplace_matrix);

        std::map<types::global_dof_index, double> boundary_values;
        VectorTools::interpolate_boundary_values(mapping,
                                                 dof_handler,
                                                 ice_boundary_id,
                                                 Functions::ConstantFunction<dim>(prm.T),
                                                 boundary_values);
        VectorTools::interpolate_boundary_values(mapping,
                                                 dof_handler,
                                                 outer_boundary_id,
                                                 Functions::ZeroFunction<dim>(),
                                                 boundary_values);

        // Sin esta llamada las condiciones de borde se calculan pero NO se aplican.
        MatrixTools::apply_boundary_values(boundary_values,
                                           system_matrix,
                                           solution,
                                           system_rhs);
    }

    template <int dim>
    void CryosuctionProblem<dim>::solve_time_step()
    {
        SolverControl solver_control(1000, 1e-10 * system_rhs.l2_norm());
        SolverCG<Vector<double>> cg(solver_control);

        PreconditionSSOR<SparseMatrix<double>> preconditioner;
        preconditioner.initialize(system_matrix, 1.0);

        cg.solve(system_matrix, solution, system_rhs, preconditioner);
        constraints.distribute(solution);

        std::cout << "  step " << timestep_number << ", t = " << time << ": "
                  << solver_control.last_step() << " CG iterations" << std::endl;
    }

    template <int dim>
    std::pair<double, double>
    CryosuctionProblem<dim>::compute_boundary_flux_and_area() const
    {
        const QGauss<dim - 1> face_quadrature(fe.degree + 1);
        FEFaceValues<dim> fe_face_values(mapping, fe, face_quadrature,
                                         update_gradients | update_normal_vectors |
                                             update_JxW_values);
        std::vector<Tensor<1, dim>> gradients(face_quadrature.size());

        double flux = 0.0, area = 0.0;
        for (const auto &cell : dof_handler.active_cell_iterators())
            for (const unsigned int f : cell->face_indices())
                if (cell->face(f)->at_boundary() &&
                    cell->face(f)->boundary_id() == ice_boundary_id)
                {
                    fe_face_values.reinit(cell, f);
                    fe_face_values.get_function_gradients(solution, gradients);
                    for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                    {
                        flux += (gradients[q] * fe_face_values.normal_vector(q)) *
                                fe_face_values.JxW(q);
                        area += fe_face_values.JxW(q);
                    }
                }
        return {flux, area};
    }

    template <int dim>
    void CryosuctionProblem<dim>::report_growth_rate() const
    {
        const auto [flux, area] = compute_boundary_flux_and_area();
        const double a = prm.inner_radius;

        const double a_dot_num = prm.rho / (1.0 + prm.T) * flux / area;
        const double a_dot_exact = prm.rho * prm.T / (1.0 + prm.T) *
                                   (1.0 / a + 1.0 / std::sqrt(numbers::PI * time));

        std::cout << "  a_dot numerico = " << a_dot_num
                  << ",  exacto = " << a_dot_exact << std::endl
                  << "  area numerica = " << area
                  << ",  exacta (octante) = " << 0.5 * numbers::PI * a * a << std::endl;
    }

    template <int dim>
    void CryosuctionProblem<dim>::output_results() const
    {
        DataOut<dim> data_out;
        data_out.attach_dof_handler(dof_handler);
        data_out.add_data_vector(solution, "Phi");
        data_out.build_patches(mapping, fe.degree);
        data_out.set_flags(DataOutBase::VtkFlags(time, timestep_number));

        const std::string filename =
            "solution-" + Utilities::int_to_string(timestep_number, 3) + ".vtk";
        std::ofstream output(filename);
        data_out.write_vtk(output);
    }

    // ------------------------------------------------------------------
    // Comparación con la solución exacta (solo tiene sentido para t > 0).
    // ------------------------------------------------------------------
    template <int dim>
    void CryosuctionProblem<dim>::compute_error() const
    {
        const ExactSolution<dim> exact(prm.T, prm.inner_radius, time);
        const QGauss<dim> quadrature(fe.degree + 2);

        Vector<float> difference_per_cell(triangulation.n_active_cells());

        VectorTools::integrate_difference(mapping, dof_handler, solution, exact,
                                          difference_per_cell, quadrature,
                                          VectorTools::L2_norm);
        const double l2_error = VectorTools::compute_global_error(
            triangulation, difference_per_cell, VectorTools::L2_norm);

        const Vector<double> zero(dof_handler.n_dofs());
        VectorTools::integrate_difference(mapping, dof_handler, zero, exact,
                                          difference_per_cell, quadrature,
                                          VectorTools::L2_norm);
        const double l2_exact = VectorTools::compute_global_error(
            triangulation, difference_per_cell, VectorTools::L2_norm);

        std::cout << "  L2 error = " << l2_error
                  << "  (relativo: " << l2_error / l2_exact << ")" << std::endl;

        // Valores puntuales a lo largo de la diagonal (1,1,1)/sqrt(3),
        // que queda en el interior del octante (no sobre un plano de simetría).
        for (const double r : {1.5, 2.0, 3.0})
        {
            Point<dim> p;
            for (unsigned int d = 0; d < dim; ++d)
                p[d] = r / std::sqrt(static_cast<double>(dim));

            const double numeric =
                VectorTools::point_value(mapping, dof_handler, solution, p);
            std::cout << "    r = " << r << ":  Phi_num = " << numeric
                      << ",  Phi_exacta = " << exact.value(p) << std::endl;
        }
    }

    template <int dim>
    void CryosuctionProblem<dim>::run()
    {
        make_grid();
        setup_system();

        // Condición inicial: gel sin secar, Phi = 1
        VectorTools::interpolate(mapping,
                                 dof_handler,
                                 Functions::ConstantFunction<dim>(1.0),
                                 old_solution);
        solution = old_solution;
        output_results();

        while (time < prm.end_time - 1e-12)
        {
            time += prm.time_step;
            ++timestep_number;

            assemble_time_step();
            solve_time_step();

            if (timestep_number % prm.output_interval == 0)
            {
                output_results();
                compute_error();
                report_growth_rate();
            }

            old_solution = solution;
        }
    }

    // La Etapa 1 solo está definida en 3D (la solución exacta es 3D).
    template class CryosuctionProblem<3>;

} // namespace cryosuction