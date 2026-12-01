/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "timeSelector.H"
#include "viscosityModel.H"
#include "incompressibleMomentumTransportModels.H"
#include "simpleControl.H"
#include "pressureReference.H"
#include "findRefCell.H"
#include "constrainPressure.H"
#include "constrainHbyA.H"
#include "adjustPhi.H"
#include "fvModels.H"
#include "fvConstraints.H"

#include "fvcDdt.H"
#include "fvcGrad.H"
#include "fvcFlux.H"

#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"

#include "OFstream.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "postProcess.H"

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "initOpt.H"   

    turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    label k = 1;
    forAll(outletCells, i) eta[outletCells[i]] = 1.0;
    eta.correctBoundaryConditions();
    
    while (simple.loop(runTime))
    {
        Info<< "Time = " << runTime.userTimeName() << nl << endl;

        scalar alphaSval = alphaS0;
        if (k >= kAlphaStart)
        {
            const scalar t =
                min(1.0, scalar(k - kAlphaStart)/max(1, kAlphaEnd - kAlphaStart));
            alphaSval = alphaS0*Foam::pow(alphaSMax/alphaS0, t);
        }
        const dimensionedScalar alphaS
        (
            "alphaS", dimensionSet(0,0,-1,0,0,0,0), alphaSval
        );

        alpha = alphaS - alphaS*eta*(1+q)/(eta+q);
        alpha.correctBoundaryConditions();

        dT = dTs + (dTf - dTs)*pow(eta, b);
        dT.correctBoundaryConditions();
        
        turbulence->predict();

        for(label i=0;i<innerIt;i++)
        {
            #include "UEqn.H"
        }

        fvScalarMatrix TEqn(fvm::div(phi, T) - fvm::laplacian(dT, T));
        TEqn.relax();
        solve(TEqn);

        turbulence->predict();
        nu = turbulence->nuEff();
        nu.correctBoundaryConditions();

        scalar J = 0, Qin = 0, Qout = 0;
        scalar pInSum = 0, Ain = 0, pOutSum = 0, Aout = 0;

        forAll(ioPatches, i)
        {
            const label patchi = ioPatches[i];
            const scalarField& pb    = p.boundaryField()[patchi];
            const vectorField& Ub    = U.boundaryField()[patchi];
            const scalarField& phib  = phi.boundaryField()[patchi];
            const scalarField& magSf = mesh.magSf().boundaryField()[patchi];

            forAll(phib, f)
            {
                J += (pb[f] + 0.5*magSqr(Ub[f]))*phib[f];

                if (phib[f] < 0)
                {
                    Qin    -= phib[f];
                    pInSum += pb[f]*magSf[f];
                    Ain    += magSf[f];
                }
                else
                {
                    Qout    += phib[f];
                    pOutSum += pb[f]*magSf[f];
                    Aout    += magSf[f];
                }
            }
        }
        reduce(J,       sumOp<scalar>());
        reduce(Qin,     sumOp<scalar>());
        reduce(Qout,    sumOp<scalar>());
        reduce(pInSum,  sumOp<scalar>());
        reduce(Ain,     sumOp<scalar>());
        reduce(pOutSum, sumOp<scalar>());
        reduce(Aout,    sumOp<scalar>());

        const scalar pInMean  = pInSum/max(Ain, SMALL);
        const scalar pOutMean = pOutSum/max(Aout, SMALL);
        const scalar dpKin    = pInMean - pOutMean;

        scalar sumUch = 0; label nCh = 0;
        forAll(eta, celli)
        {
            if (eta[celli] > 0.5) { sumUch += mag(U[celli]); ++nCh; }
        }
        reduce(sumUch, sumOp<scalar>());
        reduce(nCh,    sumOp<label>());
        const scalar uCh = sumUch/max(nCh, 1);

        const scalar alphaSuggested = 5000.0*(dpKin/Lref)/max(uCh, SMALL);

        #include "updateEta.H"

        const scalar nuMinF = gMin(nu.primitiveField());
        const scalar nuMaxF = gMax(nu.primitiveField());
        const scalar etaMinF = gMin(eta.primitiveField());
        const scalar etaMaxF = gMax(eta.primitiveField());

        Info<< "k=" << k
            << "  J=" << J
            << "  VF=" << VF << "  VFadj=" << VFadj << "  VFbin=" << VFbin
            << "  Mgray=" << Mgray << "  E=" << E
            << "  eta=[" << etaMinF << ", " << etaMaxF << "]"
            << "  nu=[" << nuMinF << ", " << nuMaxF << "]" << nl
            << "Qin=" << Qin << "  Qout=" << Qout
            << "  dpKin=" << dpKin << "  uCh=" << uCh
            << "  alphaS_sugerido=" << alphaSuggested << nl << endl;

        if (logFile.valid())
        {
            logFile()
                << k << " " << J << " " << VF << " " << VFadj << " "
                << VFbin << " " << Mgray << " " << E << " "
                << etaMinF << " " << etaMaxF << " "
                << nuMinF << " " << nuMaxF << " "
                << Qin << " " << Qout << " " << dpKin << " " << uCh << " "
                << alphaSval << " " << beta << endl;
        }

        viscosity->correct();
        turbulence->correct();

        runTime.write();

        Info<< "ExecutionTime = "
            << runTime.elapsedCpuTime()
            << " s\n\n" << endl;
        k++;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
