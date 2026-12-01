// --- Campo de potencia de flujo, no negativo ---
F = (p + 0.5*magSqr(U))*mag(U);
forAll(F, celli) F[celli] = max(F[celli], 0.0);
F.correctBoundaryConditions();

// --- Recorte adaptativo de F (aplana F dentro del canal) ---
if (k >= kCap)
{
    scalar sumFc = 0.0;
    label nChF = 0;
    forAll(eta, celli)
    {
        if (eta[celli] > 0.5) { sumFc += F[celli]; ++nChF; }
    }
    reduce(sumFc, sumOp<scalar>());
    reduce(nChF,  sumOp<label>());

    if (nChF > 0)
    {
        const scalar Fcap = cCap*sumFc/nChF;
        forAll(F, celli) F[celli] = min(F[celli], Fcap);
        F.correctBoundaryConditions();
    }
}

// --- Paso heuristico (signo del codigo de referencia) ---
forAll(eta, celli)
{
    eta[celli] = min(etaMax, max(etaMin, eta[celli] + lambda*F[celli]));
}

// --- Relajacion (Ec. 11) con umbral progresivo ---
bool relaxNow = false;
forAll(relaxIters, i) if (relaxIters[i] == k) relaxNow = true;

scalar rNow = r0;
if (k >= kRStart)
{
    rNow = r0 + (rMax - r0)*min(1.0, scalar(k - kRStart)/max(1, kREnd - kRStart));
}
if (relaxNow)
{
    forAll(eta, celli) if (eta[celli] < rNow) eta[celli] = 0.0;
}

// --- Proyeccion de Heaviside con continuacion de beta ---
scalar beta = 0.0;
if (k >= projStart)
{
    beta = min
    (
        betaMax,
        beta0*Foam::pow(2.0, scalar(k - projStart)/betaDoubleEvery)
    );

    const scalar th  = projThreshold;
    const scalar t0  = Foam::tanh(beta*th);
    const scalar den = t0 + Foam::tanh(beta*(1.0 - th));

    forAll(eta, celli)
    {
        eta[celli] = (t0 + Foam::tanh(beta*(eta[celli] - th)))/den;
    }
}

// --- Ajuste EXACTO de VF: mean(min(1, E*eta)) = VFobj ---
const scalar VF = gAverage(eta.primitiveField());
scalar E = VFobj/max(VF, SMALL);

if (E*gMax(eta.primitiveField()) > 1.0)   // solo si hay recorte
{
    auto meanClipped = [&](const scalar EE)
    {
        scalar s = 0.0;
        forAll(eta, celli) s += min(etaMax, EE*eta[celli]);
        reduce(s, sumOp<scalar>());
        return s/Nglobal;
    };

    scalar Elo = 0.0, Ehi = max(E, 1.0);
    for (label it = 0; it < 60 && meanClipped(Ehi) < VFobj; ++it) Ehi *= 2.0;
    for (label it = 0; it < 40; ++it)
    {
        const scalar Emid = 0.5*(Elo + Ehi);
        if (meanClipped(Emid) < VFobj) Elo = Emid; else Ehi = Emid;
    }
    E = 0.5*(Elo + Ehi);
}

forAll(eta, celli) eta[celli] = min(etaMax, max(etaMin, E*eta[celli]));
forAll(outletCells, i) eta[outletCells[i]] = 1.0;
eta.correctBoundaryConditions();

// --- Metricas ---
scalar sumGray = 0.0, sumBin = 0.0;
forAll(eta, celli)
{
    sumGray += 4.0*eta[celli]*(1.0 - eta[celli]);
    sumBin  += (eta[celli] > 0.5 ? 1.0 : 0.0);
}
reduce(sumGray, sumOp<scalar>());
reduce(sumBin,  sumOp<scalar>());

const scalar VFadj = gAverage(eta.primitiveField());
const scalar Mgray = sumGray/Nglobal;
const scalar VFbin = sumBin/Nglobal;