Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field T\n" << endl;
volScalarField T
(
    IOobject
    (
        "T",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field eta\n" << endl;
volScalarField eta
(
    IOobject
    (
        "eta",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


pressureReference pressureReference(p, simple.dict());
mesh.schemes().setFluxRequired(p.name());


autoPtr<viscosityModel> viscosity(viscosityModel::New(mesh));
autoPtr<incompressible::momentumTransportModel> turbulence
(
    incompressible::momentumTransportModel::New(U, phi, viscosity)
);

volScalarField alpha
(
    IOobject
    (
        "alpha", 
        runTime.name(), 
        mesh, 
        IOobject::NO_READ, 
        IOobject::AUTO_WRITE
    ),
    mesh, 
    dimensionedScalar(dimensionSet(0,0,-1,0,0,0,0), 0) 
);

volScalarField dT
(
    IOobject
    (
        "dT", 
        runTime.name(), 
        mesh, 
        IOobject::NO_READ, 
        IOobject::AUTO_WRITE
    ),
    mesh, 
    dimensionedScalar(dimensionSet(0,2,-1,0,0,0,0), 0) 
);

volScalarField F
(
    IOobject
    (
        "F", 
        runTime.name(), 
        mesh, 
        IOobject::NO_READ, 
        IOobject::AUTO_WRITE
    ),
    mesh, 
    dimensionedScalar(dimensionSet(0,3,-3,0,0,0,0), 0) 
);

volScalarField nu
(
    IOobject
    (
        "nu", 
        runTime.name(), 
        mesh, 
        IOobject::NO_READ, 
        IOobject::AUTO_WRITE
    ),
    mesh, 
    dimensionedScalar(dimKinematicViscosity, 0)
);

#include "createFvModels.H"
#include "createFvConstraints.H"
