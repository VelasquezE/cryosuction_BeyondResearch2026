#include "cryosuction.h"

#include <exception>
#include <iostream>

int main()
{
    try
    {
        // Para cambiar parámetros: editar los campos de `prm` (ver cryosuction.h)
        cryosuction::Parameters prm;
        // prm.T = 1.0;
        // prm.n_global_refinements = 3;
        // prm.time_step = 0.01;

        cryosuction::CryosuctionProblem<3> problem(prm);
        problem.run();
    }
    catch (std::exception &exc)
    {
        std::cerr << std::endl
                  << "----------------------------------------------------" << std::endl
                  << "Exception on processing: " << std::endl
                  << exc.what() << std::endl
                  << "Aborting!" << std::endl
                  << "----------------------------------------------------" << std::endl;
        return 1;
    }
    catch (...)
    {
        std::cerr << std::endl
                  << "----------------------------------------------------" << std::endl
                  << "Unknown exception!" << std::endl
                  << "Aborting!" << std::endl
                  << "----------------------------------------------------" << std::endl;
        return 1;
    }

    return 0;
}