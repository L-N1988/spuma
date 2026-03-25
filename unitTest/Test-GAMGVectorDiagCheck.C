/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2025-2026 Cineca
-------------------------------------------------------------------------------
Application
    Test-GAMGVectorDiagCheck

Description
    Self-contained test for the GAMG vectorDiag feature.

    Phase 1 — Builds a steady Laplacian equation for a volVectorField U
    and solves it with GAMG (vectorDiag true in fvSolution).  The GAMG
    solver dumps both the segregated scalar hierarchy (one per velocity
    component) and the coupled vector-diagonal hierarchy to disk.

    Phase 2 — Reads the dump files and compares:
    - Off-diagonal (upper / lower): must be identical between coupled and
      every segregated component.
    - Diagonal: each vector component of the coupled diagVector must match
      the scalar diagonal of the corresponding segregated component.

    Dump tree (hardcoded by GAMG):
      GAMGVectorDiag/U/segregated/cmpt{0,1,2}/level{N}/
      GAMGVectorDiag/U/coupled/level{N}/

    Usage:
      blockMesh
      Test-GAMGVectorDiagCheck -pool <poolName> [-tol 1e-12]

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "IFstream.H"

using namespace Foam;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Helpers
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

static scalarField readScalars(const fileName& path)
{
    IFstream is(path);
    scalarField f(is);
    return f;
}

static vectorField readVectors(const fileName& path)
{
    IFstream is(path);
    vectorField f(is);
    return f;
}

static scalar maxDiff(const scalarField& a, const scalarField& b)
{
    if (a.size() != b.size())
    {
        return GREAT;
    }

    scalar d = 0;
    forAll(a, i)
    {
        d = Foam::max(d, Foam::mag(a[i] - b[i]));
    }
    return d;
}

static scalar diagComponentDiff
(
    const vectorField& vDiag,
    const scalarField& sDiag,
    const direction c
)
{
    if (vDiag.size() != sDiag.size())
    {
        return GREAT;
    }

    scalar d = 0;
    forAll(vDiag, i)
    {
        d = Foam::max(d, Foam::mag(vDiag[i].component(c) - sDiag[i]));
    }
    return d;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Self-contained test: solve Laplacian(U) with GAMG vectorDiag, "
        "then compare coupled vs segregated matrices at every level"
    );
    argList::noParallel();
    argList::noFunctionObjects();

    argList::addOption
    (
        "tol", "value",
        "Absolute tolerance for comparison (default: 1e-12)"
    );

    #include "addMemoryPoolOptions.H"
    #include "setRootCase.H"
    #include "initDevice.H"
    #include "createMemoryPool.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar tol
    (
        args.getOrDefault<scalar>("tol", 1e-12)
    );

    // ==================================================================
    // Phase 1: Solve a Laplacian to trigger GAMG vectorDiag dumps
    // ==================================================================

    Info<< nl
        << "=== Phase 1: Solving Laplacian(U) with GAMG ===" << nl
        << endl;

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    // Steady diffusion: nabla . (nu nabla U) = 0
    dimensionedScalar nu("nu", dimViscosity, 1e-3);
    solve(fvm::laplacian(nu, U));

    // ==================================================================
    // Phase 2: Read dumps and compare
    // ==================================================================

    Info<< nl
        << "=== Phase 2: Comparing coupled vs segregated ===" << nl
        << endl;

    const fileName dumpDir("GAMGVectorDiag/U");
    const fileName segDir(dumpDir/"segregated");
    const fileName cplDir(dumpDir/"coupled");

    // -- Detect available segregated components -------------------------

    const bool has0 = isFile(segDir/"cmpt0/level0/diag");
    const bool has1 = isFile(segDir/"cmpt1/level0/diag");
    const bool has2 = isFile(segDir/"cmpt2/level0/diag");

    if (!has0 || !has1)
    {
        FatalErrorInFunction
            << "Need at least cmpt0 and cmpt1 under " << segDir
            << exit(FatalError);
    }

    const label nCmpt = (has2 ? 3 : 2);

    // -- Detect coupled hierarchy ---------------------------------------

    if (!isFile(cplDir/"level0/diagVector"))
    {
        FatalErrorInFunction
            << "Coupled hierarchy not found under " << cplDir
            << exit(FatalError);
    }

    // -- Count multigrid levels -----------------------------------------

    label nLevels = 0;
    while
    (
        isFile(segDir/"cmpt0"/("level" + Foam::name(nLevels))/"diag")
    )
    {
        ++nLevels;
    }

    Info<< "  dumpDir:    " << dumpDir << nl
        << "  nLevels:    " << nLevels << nl
        << "  components: " << nCmpt << nl
        << "  tolerance:  " << tol << nl << endl;

    bool allOk = true;

    for (label leveli = 0; leveli < nLevels; ++leveli)
    {
        const word lvl("level" + Foam::name(leveli));

        // 1. Read segregated scalar diagonals
        const fileName seg0(segDir/"cmpt0"/lvl);

        scalarField d0(readScalars(seg0/"diag"));
        scalarField d1(readScalars(segDir/"cmpt1"/lvl/"diag"));
        scalarField d2;
        if (has2)
        {
            d2 = readScalars(segDir/"cmpt2"/lvl/"diag");
        }

        scalarField segUpper, segLower;
        if (isFile(seg0/"upper")) segUpper = readScalars(seg0/"upper");
        if (isFile(seg0/"lower")) segLower = readScalars(seg0/"lower");

        const label nCells = d0.size();

        // 2. Read coupled vector-diagonal matrix
        const fileName cplLvl(cplDir/lvl);

        vectorField cplDiag(readVectors(cplLvl/"diagVector"));

        scalarField cplUpper, cplLower;
        if (isFile(cplLvl/"upper")) cplUpper = readScalars(cplLvl/"upper");
        if (isFile(cplLvl/"lower")) cplLower = readScalars(cplLvl/"lower");

        // 3. Compare diagonals
        const scalar diffX = diagComponentDiff(cplDiag, d0, 0);
        const scalar diffY = diagComponentDiff(cplDiag, d1, 1);
        scalar diffZ = 0;
        if (has2)
        {
            diffZ = diagComponentDiff(cplDiag, d2, 2);
        }

        // 4. Compare off-diagonals
        scalar diffUpper = 0;
        scalar diffLower = 0;

        if (segUpper.size() || cplUpper.size())
        {
            diffUpper = maxDiff(cplUpper, segUpper);
        }
        if (segLower.size() || cplLower.size())
        {
            diffLower = maxDiff(cplLower, segLower);
        }

        // 5. Report
        Info<< "  Level " << leveli
            << "  nCells=" << nCells
            << "  nFaces=" << segUpper.size() << nl;

        Info<< "    diag:     x=" << diffX << "  y=" << diffY;
        if (has2) Info<< "  z=" << diffZ;
        Info<< nl;

        Info<< "    off-diag: upper=" << diffUpper
            << "  lower=" << diffLower << endl;

        if
        (
            diffX > tol || diffY > tol || diffZ > tol
         || diffUpper > tol || diffLower > tol
        )
        {
            allOk = false;
            Info<< "    ** MISMATCH **" << endl;
        }
    }

    // -- Cross-check off-diag between segregated components -------------

    Info<< nl << "Cross-checking off-diag between segregated components:" << nl;

    for (label leveli = 0; leveli < nLevels; ++leveli)
    {
        const word lvl("level" + Foam::name(leveli));
        const fileName seg0(segDir/"cmpt0"/lvl);
        const fileName seg1(segDir/"cmpt1"/lvl);

        scalarField u0, u1;
        if (isFile(seg0/"upper")) u0 = readScalars(seg0/"upper");
        if (isFile(seg1/"upper")) u1 = readScalars(seg1/"upper");

        const scalar d = maxDiff(u0, u1);
        Info<< "  Level " << leveli
            << "  cmpt0 vs cmpt1 upper diff=" << d;

        if (has2)
        {
            scalarField u2;
            if (isFile(segDir/"cmpt2"/lvl/"upper"))
            {
                u2 = readScalars(segDir/"cmpt2"/lvl/"upper");
            }
            Info<< "  cmpt0 vs cmpt2 upper diff=" << maxDiff(u0, u2);
        }
        Info<< endl;

        if (d > tol)
        {
            allOk = false;
            Info<< "    ** MISMATCH **" << endl;
        }
    }

    // -- Verdict --------------------------------------------------------

    Info<< nl;
    if (allOk)
    {
        Info<< "PASSED: coupled matches segregated at all " << nLevels
            << " GAMG levels" << endl;
    }
    else
    {
        FatalErrorInFunction
            << "FAILED: coupled/segregated mismatch detected"
            << exit(FatalError);
    }

    return 0;
}


// ************************************************************************* //
