IOdictionary optimizationControl
(
    IOobject
    (
        "optimizationControl", 
        runTime.constant(), 
        mesh,
        IOobject::MUST_READ_IF_MODIFIED, 
        IOobject::NO_WRITE
    )
);

const label   innerIt  = optimizationControl.lookupOrDefault<label>("innerIt", 50);
const scalar  lambda   = optimizationControl.lookupOrDefault<scalar>("lambda", 1e-7);
const scalar  VFobj    = optimizationControl.lookupOrDefault<scalar>("VFobj", 0.15);
const labelList relaxIters(optimizationControl.lookup("relaxIters"));

const scalar qVal      = optimizationControl.lookupOrDefault<scalar>("q", 0.01);
const scalar bVal      = optimizationControl.lookupOrDefault<scalar>("b", 3.0);
const scalar alphaS0   = optimizationControl.lookupOrDefault<scalar>("alphaS0", 1e7);
const scalar alphaSMax = optimizationControl.lookupOrDefault<scalar>("alphaSMax", 1e9);
const label  kAlphaStart = optimizationControl.lookupOrDefault<label>("kAlphaStart", 50);
const label  kAlphaEnd   = optimizationControl.lookupOrDefault<label>("kAlphaEnd", 150);

const dimensionedScalar q("q", dimless, qVal);
const dimensionedScalar b("b", dimless, bVal);

// ---------------------------------------------------------------
//  Celdas adyacentes al outlet: eta = 1 forzado
// ---------------------------------------------------------------
const word outletPatchName =
    optimizationControl.lookupOrDefault<word>("outletPatch", "outlet");

labelList outletCells;
{
    label patchi = -1;
    forAll(mesh.boundary(), pj)
    {
        if (mesh.boundary()[pj].name() == outletPatchName)
        {
            patchi = pj;
            break;
        }
    }

    if (patchi < 0)
    {
        FatalErrorInFunction
            << "Parche '" << outletPatchName << "' no existe en la malla."
            << nl << exit(FatalError);
    }

    const labelUList& fc = mesh.boundary()[patchi].faceCells();

    boolList marked(mesh.nCells(), false);
    forAll(fc, f) marked[fc[f]] = true;

    forAll(marked, celli)
    {
        if (marked[celli]) outletCells.append(celli);
    }
}

Info<< "Outlet cells forced to eta = 1: "
    << returnReduce(outletCells.size(), sumOp<label>()) << nl << endl;


const dimensionedScalar dTf
(
    "dTf", dimensionSet(0,2,-1,0,0,0,0),
    optimizationControl.lookupOrDefault<scalar>("dTf", 1e-7)
);
const dimensionedScalar dTs
(
    "dTs", dimensionSet(0,2,-1,0,0,0,0),
    optimizationControl.lookupOrDefault<scalar>("dTs", 1.5e-5)
);

const scalar Lref = optimizationControl.lookupOrDefault<scalar>("Lref", 0.1);

// --- Relajacion con umbral progresivo ---
const scalar r0      = optimizationControl.lookupOrDefault<scalar>("r", 0.1);
const scalar rMax    = optimizationControl.lookupOrDefault<scalar>("rMax", 0.2);
const label  kRStart = optimizationControl.lookupOrDefault<label>("kRStart", 250);
const label  kREnd   = optimizationControl.lookupOrDefault<label>("kREnd", 400);

// --- Recorte adaptativo de F (fase de binarizacion) ---
const label  kCap = optimizationControl.lookupOrDefault<label>("kCap", 150);
const scalar cCap = optimizationControl.lookupOrDefault<scalar>("cCap", 0.3);

// --- Proyeccion de Heaviside (tanh) ---
const label  projStart       = optimizationControl.lookupOrDefault<label>("projStart", 250);
const scalar beta0           = optimizationControl.lookupOrDefault<scalar>("beta0", 1.0);
const scalar betaMax         = optimizationControl.lookupOrDefault<scalar>("betaMax", 64.0);
const scalar betaDoubleEvery = optimizationControl.lookupOrDefault<scalar>("betaDoubleEvery", 25.0);
const scalar projThreshold   = optimizationControl.lookupOrDefault<scalar>("projThreshold", 0.5);

wordList ioPatchNames(optimizationControl.lookup("ioPatches"));
labelList ioPatches(ioPatchNames.size());

forAll(ioPatchNames, i)
{
    ioPatches[i] = -1;

    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].name() == ioPatchNames[i])
        {
            ioPatches[i] = patchi;
            break;
        }
    }

    if (ioPatches[i] < 0)
    {
        wordList available(mesh.boundary().size());
        forAll(mesh.boundary(), patchi)
        {
            available[patchi] = mesh.boundary()[patchi].name();
        }

        FatalErrorInFunction
            << "Parche '" << ioPatchNames[i] << "' de ioPatches no existe." << nl
            << "Disponibles: " << available << nl
            << exit(FatalError);
    }
}

const label Nglobal = returnReduce(mesh.nCells(), sumOp<label>());
const scalar etaMin = 0.0, etaMax = 1.0;

Info<< "Design region: " << Nglobal << " cells" << nl
    << "VFobj = " << VFobj << ", lambda = " << lambda << nl << endl;

// --- Log solo en el master ---
autoPtr<OFstream> logFile;
if (Pstream::master())
{
    logFile.reset(new OFstream("hRunnersFoam.log"));
    logFile()
        << "# k J VF VFadj VFbin Mgray E etaMin etaMax nuMin nuMax "
        << "Qin Qout dpKin uCh alphaS beta" << endl;
}
