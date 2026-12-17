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
                                                 Functions::ConstantFunction<dim>(1 + prm.T),
                                                 boundary_values);
        VectorTools::interpolate_boundary_values(mapping,
                                                 dof_handler,
                                                 outer_boundary_id,
                                                 Functions::ConstantFunction<dim>(1.0),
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
        const auto [flux_grad, area] = compute_boundary_flux_and_area();
        const double flux_cons = compute_consistent_flux();
        const double a = prm.inner_radius;
        const double factor = prm.rho / (1.0 + prm.T);

        const double a_dot_grad = factor * flux_grad / area;
        const double a_dot_cons = factor * flux_cons / area;
        const double a_dot_exact = factor * prm.T *
                                   (1.0 / a + 1.0 / std::sqrt(numbers::PI * time));
        const double area_exact = 0.5 * numbers::PI * a * a;

        std::ofstream out("adot.csv", std::ios::app);
        out.precision(10);
        out << time << "," << a_dot_grad << "," << a_dot_cons << ","
            << a_dot_exact << "," << area << "," << area_exact << "\n";

        if (timestep_number % prm.output_interval == 0)
            std::cout << "  a_dot (flux) = " << a_dot_cons
                      << ", (gradient) = " << a_dot_grad
                      << ", exact = " << a_dot_exact
                      << ";  area = " << area << " (exact " << area_exact << ")"
                      << std::endl;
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
    void CryosuctionProblem<dim>::init_results_files() const
    {
        std::ofstream errors("errors.csv");
        errors << "t,l2_error,l2_relative\n";
        std::ofstream profiles("profiles.csv");
        profiles << "t,r,phi_num,phi_exact\n";
        std::ofstream adot("adot.csv");
        adot << "t,adot_gradient,adot_flux,adot_exact,area_num,area_exact\n";
    }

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

        std::ofstream out("errors.csv", std::ios::app);
        out.precision(10);
        out << time << "," << l2_error << "," << l2_error / l2_exact << "\n";
    }

    template <int dim>
    void CryosuctionProblem<dim>::write_profile_data() const
    {
        const ExactSolution<dim> exact(prm.T, prm.inner_radius, time);
        const unsigned int n_points = 120;
        const double a = prm.inner_radius, L = prm.outer_radius;

        const double d_min = 0.01, d_max = (L - a) - 0.01;
        const double ratio = std::pow(d_max / d_min, 1.0 / (n_points - 1));

        std::ofstream out("profiles.csv", std::ios::app);
        out.precision(10);
        for (unsigned int i = 0; i < n_points; ++i)
        {
            const double r = a + d_min * std::pow(ratio, i);

            Point<dim> p;
            for (unsigned int d = 0; d < dim; ++d)
            {
                p[d] = r / std::sqrt(static_cast<double>(dim));
            }

            try
            {
                const double numeric =
                    VectorTools::point_value(mapping, dof_handler, solution, p);
                out << time << "," << r << "," << numeric << "," << exact.value(p) << "\n";
            }
            catch (const std::exception &)
            {
                // Punto no encontrado, demasiado cerca de la superficie
            }
        }
    }

    template <int dim>
    double CryosuctionProblem<dim>::compute_consistent_flux() const
    {
        // Flux through the ice surface from the residual of the discrete equation
        // at the ice nodes: sum_i [ M (Phi^n - Phi^{n-1})/k + A (theta Phi^n + (1-theta) Phi^{n-1}) ]_i
        Vector<double> residual(solution.size()), tmp(solution.size()), diff(solution);

        diff -= old_solution;
        mass_matrix.vmult(residual, diff);
        residual /= prm.time_step;

        laplace_matrix.vmult(tmp, solution);
        residual.add(prm.theta, tmp);
        laplace_matrix.vmult(tmp, old_solution);
        residual.add(1.0 - prm.theta, tmp);

        std::map<types::global_dof_index, double> ice_dofs;
        VectorTools::interpolate_boundary_values(mapping, dof_handler, ice_boundary_id,
                                                 Functions::ZeroFunction<dim>(), ice_dofs);
        double flux = 0.0;
        for (const auto &entry : ice_dofs)
            flux += residual[entry.first];
        return flux;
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

        init_results_files();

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

                for (const double tp : prm.profile_times)
                {
                    if (std::abs(time - tp) < 0.5 * prm.time_step)
                    {
                        write_profile_data();
                        break;
                    }
                }
            }

            report_growth_rate();
            old_solution = solution;
        }
    }

    // La Etapa 1 solo está definida en 3D (la solución exacta es 3D).
    template class CryosuctionProblem<3>;

} // namespace cryosuction