/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2025 Cineca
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

Description
    Dump GAMG matrices to text files for external comparison.

    Writes two sets:
      segregated/ — standard scalar GAMG hierarchy (one per component)
      coupled/    — vector-diagonal matrix independently restricted
                    through the same agglomeration

    Uses the existing LduMatrix<vector, vector, scalar> template.
    Activate with "vectorDiag true;" in fvSolution.

\*---------------------------------------------------------------------------*/

#include "GAMGSolver.H"
#include "LduMatrix.H"
#include "OFstream.H"
#include "IFstream.H"
#include "OSspecific.H"

// Convenience typedef
typedef Foam::LduMatrix<Foam::vector, Foam::vector, Foam::scalar> vectorLduMatrix;

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::GAMGSolver::dumpGAMGMatrices(const direction cmpt) const
{
    // Derive base field name (strip trailing x/y/z)
    word baseField(fieldName_);
    if (!baseField.empty())
    {
        const char s = baseField[baseField.size() - 1];
        if
        (
            (cmpt == 0 && s == 'x')
         || (cmpt == 1 && s == 'y')
         || (cmpt == 2 && s == 'z')
        )
        {
            baseField.resize(baseField.size() - 1);
        }
    }

    const fileName rootDir("GAMGVectorDiag"/baseField);

    // ---------------------------------------------------------------
    // 1. Write the segregated scalar GAMG hierarchy for this component
    // ---------------------------------------------------------------

    const fileName segDir
    (
        rootDir/"segregated"/"cmpt" + Foam::name(label(cmpt))
    );

    for (label leveli = 0; leveli <= matrixLevels_.size(); ++leveli)
    {
        if (leveli > 0 && !matrixLevels_.set(leveli - 1))
        {
            continue;
        }

        const lduMatrix& mat = matrixLevel(leveli);
        const fileName lvlDir(segDir/"level" + Foam::name(leveli));
        mkDir(lvlDir);

        { OFstream os(lvlDir/"diag");      os << mat.diag() << nl; }
        { OFstream os(lvlDir/"lowerAddr");  os << mat.lduAddr().lowerAddr() << nl; }
        { OFstream os(lvlDir/"upperAddr");  os << mat.lduAddr().upperAddr() << nl; }

        if (mat.hasUpper())
        {
            OFstream os(lvlDir/"upper");
            os << mat.upper() << nl;
        }
        if (mat.hasLower())
        {
            OFstream os(lvlDir/"lower");
            os << mat.lower() << nl;
        }
    }

    // Save finest-level diagonal so the next component can read it
    {
        const fileName cmptDiagDir(rootDir/"cmptDiag");
        mkDir(cmptDiagDir);
        OFstream os(cmptDiagDir/("cmpt" + Foam::name(label(cmpt))));
        os.precision(18);
        os << matrix_.diag() << nl;
    }

    // ---------------------------------------------------------------
    // 2. Build and write the coupled (vector-diagonal) hierarchy.
    //    Only possible once all component diags are on disk.
    // ---------------------------------------------------------------

    const fileName diagFile0(rootDir/"cmptDiag"/"cmpt0");
    const fileName diagFile1(rootDir/"cmptDiag"/"cmpt1");

    if (!isFile(diagFile0) || !isFile(diagFile1))
    {
        return;
    }

    scalarField dx0, dy0;
    { IFstream is(diagFile0); is >> dx0; }
    { IFstream is(diagFile1); is >> dy0; }

    scalarField dz0(dx0.size(), scalar(0));
    const fileName diagFile2(rootDir/"cmptDiag"/"cmpt2");
    if (isFile(diagFile2))
    {
        IFstream is(diagFile2);
        is >> dz0;
    }

    // Build the vector-diagonal hierarchy using LduMatrix<vector,vector,scalar>
    const label nLevels = matrixLevels_.size() + 1;
    PtrList<vectorLduMatrix> vdLevels(nLevels);

    // Level 0: assemble vector diagonal from per-component scalars
    {
        const lduMesh& mesh0 = matrixLevel(0).mesh();
        vdLevels.set(0, new vectorLduMatrix(mesh0));

        vectorField& vd = vdLevels[0].diag();
        forAll(vd, i)
        {
            vd[i] = vector(dx0[i], dy0[i], dz0[i]);
        }

        const lduMatrix& mat0 = matrixLevel(0);
        if (mat0.hasUpper())
        {
            vdLevels[0].upper() = mat0.upper();
        }
        if (mat0.hasLower())
        {
            vdLevels[0].lower() = mat0.lower();
        }
    }

    // Coarse levels: independent vector restriction
    for (label leveli = 0; leveli < matrixLevels_.size(); ++leveli)
    {
        if (!matrixLevels_.set(leveli))
        {
            continue;
        }

        const lduMesh& coarseMesh = matrixLevels_[leveli].mesh();
        vdLevels.set(leveli + 1, new vectorLduMatrix(coarseMesh));

        vectorField& coarseVDiag = vdLevels[leveli + 1].diag();

        // Restrict vector diagonal: sum fine vectors into coarse cells
        agglomeration_.restrictField
        (
            coarseVDiag,
            vdLevels[leveli].diag(),
            leveli,
            false
        );

        // Off-diagonal agglomeration
        const lduMatrix& fineMatrix = matrixLevel(leveli);
        const labelList& faceRestrictAddr =
            agglomeration_.faceRestrictAddressing(leveli);
        const boolList& faceFlipMap =
            agglomeration_.faceFlipMap(leveli);

        if (fineMatrix.hasLower())
        {
            const scalarField& fineUpper = fineMatrix.upper();
            const scalarField& fineLower = fineMatrix.lower();
            scalarField& coarseUpper = vdLevels[leveli + 1].upper();
            scalarField& coarseLower = vdLevels[leveli + 1].lower();

            forAll(faceRestrictAddr, fi)
            {
                const label cf = faceRestrictAddr[fi];
                if (cf >= 0)
                {
                    if (!faceFlipMap[fi])
                    {
                        coarseUpper[cf] += fineUpper[fi];
                        coarseLower[cf] += fineLower[fi];
                    }
                    else
                    {
                        coarseUpper[cf] += fineLower[fi];
                        coarseLower[cf] += fineUpper[fi];
                    }
                }
                else
                {
                    const scalar c = fineUpper[fi] + fineLower[fi];
                    coarseVDiag[-1 - cf] += vector(c, c, c);
                }
            }
        }
        else if (fineMatrix.hasUpper())
        {
            const scalarField& fineUpper = fineMatrix.upper();
            scalarField& coarseUpper = vdLevels[leveli + 1].upper();

            forAll(faceRestrictAddr, fi)
            {
                const label cf = faceRestrictAddr[fi];
                if (cf >= 0)
                {
                    coarseUpper[cf] += fineUpper[fi];
                }
                else
                {
                    const scalar c = 2*fineUpper[fi];
                    coarseVDiag[-1 - cf] += vector(c, c, c);
                }
            }
        }
    }

    // Write the coupled hierarchy
    const fileName cplDir(rootDir/"coupled");

    for (label leveli = 0; leveli < nLevels; ++leveli)
    {
        if (!vdLevels.set(leveli))
        {
            continue;
        }

        const vectorLduMatrix& vd = vdLevels[leveli];
        const lduMatrix& mat = matrixLevel(leveli);
        const fileName lvlDir(cplDir/"level" + Foam::name(leveli));
        mkDir(lvlDir);

        { OFstream os(lvlDir/"diagVector"); os << vd.diag() << nl; }
        { OFstream os(lvlDir/"lowerAddr");  os << mat.lduAddr().lowerAddr() << nl; }
        { OFstream os(lvlDir/"upperAddr");  os << mat.lduAddr().upperAddr() << nl; }

        if (vd.hasUpper())
        {
            OFstream os(lvlDir/"upper");
            os << vd.upper() << nl;
        }
        if (vd.hasLower())
        {
            OFstream os(lvlDir/"lower");
            os << vd.lower() << nl;
        }
    }

    Info<< "GAMGSolver::dumpGAMGMatrices wrote to " << rootDir << endl;
}


// ************************************************************************* //
