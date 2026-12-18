/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2022
     \\/     M anipulation  | Synthetik Applied Technologies
-------------------------------------------------------------------------------
License
    This file is a derivative work of OpenFOAM.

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
    Prediction of the cells polyhedralRefinement makes from a split or a
    merge, to leave out those that would invert a face pyramid

\*---------------------------------------------------------------------------*/

#include "fvMeshPolyRefiner.H"
#include "syncTools.H"
#include "globalIndex.H"
#include "EdgeMap.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{

// Area vector and centre of a polygon, by triangles around its point average
void polygonGeometry
(
    const Foam::UList<Foam::point>& p,
    Foam::vector& S,
    Foam::point& C
)
{
    using namespace Foam;

    point avg(Zero);
    for (const point& pt : p)
    {
        avg += pt;
    }
    avg /= p.size();

    S = Zero;
    forAll(p, i)
    {
        S += 0.5*((p[i] - avg) ^ (p[p.fcIndex(i)] - avg));
    }

    const vector n = S/(mag(S) + VSMALL);
    scalar sumA = 0;
    vector sumAc(Zero);
    forAll(p, i)
    {
        const scalar a =
            0.5*(((p[i] - avg) ^ (p[p.fcIndex(i)] - avg)) & n);
        sumA += a;
        sumAc += a*(p[i] + p[p.fcIndex(i)] + avg)/3;
    }
    C = mag(sumA) > VSMALL ? point(sumAc/sumA) : avg;
}

// The child face polyhedralRefinement makes from face f at anchor fp: the
// anchor, the face points up to the next edge's mid point, the face centre,
// then from the previous edge's mid point back to the anchor. An edge's mid
// point is its point one level above the anchors, or a new point halfway
void splitFacePolygon
(
    const Foam::face& f,
    const Foam::pointField& pts,
    const Foam::labelList& pointLevel,
    const Foam::label anchorLevel,
    const Foam::label fp,
    const Foam::point& faceCentre,
    Foam::DynamicList<Foam::point>& poly
)
{
    using namespace Foam;

    // Points from anchor i (excluded) to the next anchor (excluded)
    auto between = [&](const label i)
    {
        DynamicList<label> pts;
        for (label j = f.fcIndex(i); pointLevel[f[j]] > anchorLevel; j = f.fcIndex(j))
        {
            pts.append(j);
        }
        return pts;
    };
    auto nextAnchor = [&](const label i)
    {
        label j = f.fcIndex(i);
        while (pointLevel[f[j]] > anchorLevel)
        {
            j = f.fcIndex(j);
        }
        return j;
    };
    auto prevAnchor = [&](const label i)
    {
        label j = f.rcIndex(i);
        while (pointLevel[f[j]] > anchorLevel)
        {
            j = f.rcIndex(j);
        }
        return j;
    };

    poly.clear();
    poly.append(pts[f[fp]]);

    // Forward to the mid point of the edge to the next anchor
    const DynamicList<label> fwd(between(fp));
    if (fwd.empty())
    {
        poly.append(0.5*(pts[f[fp]] + pts[f[nextAnchor(fp)]]));
    }
    else
    {
        for (const label j : fwd)
        {
            poly.append(pts[f[j]]);
            if (pointLevel[f[j]] == anchorLevel + 1)
            {
                break;
            }
        }
    }

    poly.append(faceCentre);

    // From the mid point of the edge to the previous anchor
    const label pa = prevAnchor(fp);
    const DynamicList<label> bwd(between(pa));
    if (bwd.empty())
    {
        poly.append(0.5*(pts[f[pa]] + pts[f[fp]]));
    }
    else
    {
        bool afterMid = false;
        for (const label j : bwd)
        {
            if (!afterMid && pointLevel[f[j]] == anchorLevel + 1)
            {
                afterMid = true;
            }
            if (afterMid)
            {
                poly.append(pts[f[j]]);
            }
        }
    }
}

// Volume-weighted check of a closed set of faces, outward area vectors
bool closedValid(const Foam::List<Foam::Pair<Foam::vector>>& faces)
{
    using namespace Foam;

    // faces: (area vector, centre)
    point est(Zero);
    for (const auto& f : faces)
    {
        est += f.second();
    }
    est /= faces.size();

    // A child that does not close was not predicted completely
    vector sumS(Zero);
    scalar sumMagS = 0;
    for (const auto& f : faces)
    {
        sumS += f.first();
        sumMagS += mag(f.first());
    }
    if (mag(sumS) > 1e-6*sumMagS)
    {
        return false;
    }

    scalar V = 0;
    vector VC(Zero);
    for (const auto& f : faces)
    {
        const scalar pyr = (f.first() & (f.second() - est))/3;
        V += pyr;
        VC += pyr*(0.75*f.second() + 0.25*est);
    }
    if (!(V > 0))
    {
        return false;
    }
    const point C = VC/V;
    for (const auto& f : faces)
    {
        if ((f.first() & (f.second() - C))/3 < -SMALL)
        {
            return false;
        }
    }
    return true;
}

} // End anonymous namespace


bool Foam::fvMeshPolyRefiner::childrenValid
(
    const label celli,
    DynamicList<point>& poly
) const
{
    const labelList& cellLevel = refiner_->cellLevel();
    const labelList& pointLevel = refiner_->pointLevel();
    const pointField& pts = mesh_.points();
    const vectorField& Cc = mesh_.cellCentres();
    const vectorField& Cf = mesh_.faceCentres();
    const faceList& faces = mesh_.faces();
    const labelList& own = mesh_.faceOwner();
    const label L = cellLevel[celli];

    // Faces of each child, keyed by its anchor point
    Map<DynamicList<Pair<vector>>> childFaces;

    // Per edge mid point: its two anchors and the mid points of the faces on
    // either side. Keyed by the mid point label, or by the anchor edge for
    // a mid point still to be added
    struct midInfo
    {
        point pos;
        DynamicList<label> anchors;
        DynamicList<label> faces;
        DynamicList<point> faceMids;
        // Per face: the anchor it was seen from, and whether the edge leaves
        // that anchor in the face's order outward from the cell
        DynamicList<label> seenFrom;
        DynamicList<bool> leaves;
    };
    // Both anchors of an edge see it from the same face, and an already
    // split face holds only one of the anchors
    auto addSeen = []
    (
        midInfo& m,
        const label anchor,
        const label faceMidKey,
        const point& faceMid,
        const bool leaves
    )
    {
        if (!m.anchors.found(anchor))
        {
            m.anchors.append(anchor);
        }
        if (!m.faces.found(faceMidKey))
        {
            m.faces.append(faceMidKey);
            m.faceMids.append(faceMid);
            m.seenFrom.append(anchor);
            m.leaves.append(leaves);
        }
    };
    EdgeMap<midInfo> newMids;
    Map<midInfo> oldMids;

    vector S;
    point C;

    for (const label facei : mesh_.cells()[celli])
    {
        const face& f = faces[facei];
        const scalar sgn = (own[facei] == celli) ? 1 : -1;

        label nAnchors = 0;
        for (const label pointi : f)
        {
            nAnchors += (pointLevel[pointi] <= L);
        }

        point faceMid;
        // Identifies the face mid point: the parts of a face split before
        // share its mid point
        label faceMidKey = -1 - facei;
        if (nAnchors == 0)
        {
            // Not a face polyhedralRefinement can split
            return false;
        }
        else if (nAnchors == 1)
        {
            // Already split: the whole face belongs to its anchor's child,
            // and its mid point is the second point one level up after it
            label anchorFp = 0;
            while (pointLevel[f[anchorFp]] > L)
            {
                ++anchorFp;
            }
            label fp = f.fcIndex(anchorFp);
            label nFound = 0;
            for (label k = 0; k < f.size(); ++k, fp = f.fcIndex(fp))
            {
                if (pointLevel[f[fp]] == L + 1 && ++nFound == 2)
                {
                    break;
                }
            }
            if (nFound < 2)
            {
                return false;
            }
            faceMid = pts[f[fp]];
            faceMidKey = f[fp];

            polygonGeometry(UIndirectList<point>(pts, f)(), S, C);
            childFaces(f[anchorFp]).append(Pair<vector>(sgn*S, C));
        }
        else
        {
            faceMid = Cf[facei];
            forAll(f, fp)
            {
                if (pointLevel[f[fp]] <= L)
                {
                    splitFacePolygon(f, pts, pointLevel, L, fp, faceMid, poly);
                    polygonGeometry(poly, S, C);
                    childFaces(f[fp]).append(Pair<vector>(sgn*S, C));
                }
            }
        }

        // Mid points of the edges between the anchors of this face
        forAll(f, fp0)
        {
            if (pointLevel[f[fp0]] > L)
            {
                continue;
            }
            for (const bool fwd : {true, false})
            {
                label fp = fwd ? f.fcIndex(fp0) : f.rcIndex(fp0);
                if (pointLevel[f[fp]] <= L)
                {
                    const edge e(f[fp0], f[fp]);
                    midInfo& m = newMids(e);
                    m.pos = e.centre(pts);
                    addSeen(m, f[fp0], faceMidKey, faceMid, fwd == (sgn > 0));
                }
                else
                {
                    while (pointLevel[f[fp]] != L + 1)
                    {
                        fp = fwd ? f.fcIndex(fp) : f.rcIndex(fp);
                    }
                    midInfo& m = oldMids(f[fp]);
                    m.pos = pts[f[fp]];
                    addSeen(m, f[fp0], faceMidKey, faceMid, fwd == (sgn > 0));
                }
            }
        }
    }

    // Each mid point is seen from both of its faces and both of its anchors
    auto addInternal = [&](const midInfo& m)
    {
        if (m.faceMids.size() != 2 || m.anchors.size() != 2)
        {
            return;
        }
        // (mid, face mid where the edge runs b to a outward, cell centre,
        // the other face mid) turns from anchor a towards anchor b
        const label a = m.anchors[0];
        const label b = m.anchors[1];
        const bool firstRunsBtoA = (m.seenFrom[0] == a) != m.leaves[0];
        poly.clear();
        poly.append(m.pos);
        poly.append(m.faceMids[firstRunsBtoA ? 0 : 1]);
        poly.append(Cc[celli]);
        poly.append(m.faceMids[firstRunsBtoA ? 1 : 0]);
        polygonGeometry(poly, S, C);
        childFaces(a).append(Pair<vector>(S, C));
        childFaces(b).append(Pair<vector>(-S, C));
    };
    forAllConstIters(newMids, iter)
    {
        addInternal(iter.val());
    }
    forAllConstIters(oldMids, iter)
    {
        addInternal(iter.val());
    }

    forAllConstIters(childFaces, iter)
    {
        if (!closedValid(iter.val()))
        {
            return false;
        }
    }
    return true;
}


Foam::labelList Foam::fvMeshPolyRefiner::unsafeMerges
(
    const labelList& splitPoints
) const
{
    const labelListList& pointCells = mesh_.pointCells();
    const cellList& cells = mesh_.cells();
    const labelList& own = mesh_.faceOwner();
    const labelList& nei = mesh_.faceNeighbour();
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();
    const vectorField& Sf = mesh_.faceAreas();
    const vectorField& Cf = mesh_.faceCentres();
    const vectorField& Cc = mesh_.cellCentres();
    const scalarField& V = mesh_.cellVolumes();

    const globalIndex globalCells(mesh_.nCells());
    const label nTotalCells = globalCells.totalSize();

    boolList merging(splitPoints.size(), true);
    while (true)
    {
        // The cell each cell ends up in: unrefinement merges the face
        // pieces between two cells that end up next to each other
        const globalIndex globalGroups(splitPoints.size());
        labelList finalCell(mesh_.nCells());
        forAll(finalCell, celli)
        {
            finalCell[celli] = globalCells.toGlobal(celli);
        }
        forAll(splitPoints, i)
        {
            if (merging[i])
            {
                for (const label celli : pointCells[splitPoints[i]])
                {
                    finalCell[celli] = nTotalCells + globalGroups.toGlobal(i);
                }
            }
        }
        labelList nbrFinalCell;
        syncTools::swapBoundaryCellList(mesh_, finalCell, nbrFinalCell);

        label nUnsafe = 0;
        Map<scalar> pyramids;
        forAll(splitPoints, i)
        {
            if (!merging[i])
            {
                continue;
            }
            const labelList& children = pointCells[splitPoints[i]];

            scalar mergedV = 0;
            vector mergedVC(Zero);
            for (const label celli : children)
            {
                mergedV += V[celli];
                mergedVC += V[celli]*Cc[celli];
            }
            if (!(mergedV > 0))
            {
                merging[i] = false;
                ++nUnsafe;
                continue;
            }
            const point C = mergedVC/mergedV;
            const label self = finalCell[children.first()];

            pyramids.clear();
            for (const label celli : children)
            {
                for (const label facei : cells[celli])
                {
                    const bool isOwner = (own[facei] == celli);
                    label other;
                    if (mesh_.isInternalFace(facei))
                    {
                        other = finalCell[isOwner ? nei[facei] : own[facei]];
                    }
                    else
                    {
                        const label patchi = patches.whichPatch(facei);
                        other =
                            patches[patchi].coupled()
                          ? nbrFinalCell[facei - mesh_.nInternalFaces()]
                          : -1 - patchi;
                    }
                    if (other == self)
                    {
                        continue;
                    }
                    const scalar pyr = Sf[facei] & (Cf[facei] - C);
                    pyramids(other) += (isOwner ? pyr : -pyr)/3;
                }
            }
            forAllConstIters(pyramids, iter)
            {
                if (iter.val() < -SMALL)
                {
                    merging[i] = false;
                    ++nUnsafe;
                    break;
                }
            }
        }
        if (returnReduce(nUnsafe, sumOp<label>()) == 0)
        {
            break;
        }
    }

    DynamicList<label> unsafe;
    forAll(splitPoints, i)
    {
        if (!merging[i])
        {
            unsafe.append(splitPoints[i]);
        }
    }
    return labelList(std::move(unsafe));
}


Foam::labelList Foam::fvMeshPolyRefiner::unsafeSplits
(
    const labelList& cellsToRefine
) const
{
    const labelList& cellLevel = refiner_->cellLevel();
    const labelList& pointLevel = refiner_->pointLevel();
    const pointField& pts = mesh_.points();
    const vectorField& Cc = mesh_.cellCentres();
    const vectorField& Cf = mesh_.faceCentres();
    const faceList& faces = mesh_.faces();
    const labelList& own = mesh_.faceOwner();
    const labelList& nei = mesh_.faceNeighbour();
    const cellList& cells = mesh_.cells();
    const label nInternalFaces = mesh_.nInternalFaces();
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();

    boolList refining(mesh_.nCells(), false);
    UIndirectList<bool>(refining, cellsToRefine) = true;
    boolList nbrRefining;
    syncTools::swapBoundaryCellList(mesh_, refining, nbrRefining);
    pointField nbrCc;
    syncTools::swapBoundaryCellPositions(mesh_, Cc, nbrCc);

    // As polyhedralRefinement::getAnchorLevel
    auto anchorLevel = [&](const label facei) -> label
    {
        const face& f = faces[facei];
        if (f.size() <= 3)
        {
            label maxLevel = labelMin;
            for (const label pointi : f)
            {
                maxLevel = max(maxLevel, pointLevel[pointi]);
            }
            return maxLevel;
        }
        const label ownLevel = cellLevel[own[facei]];
        for (const label level : {ownLevel, ownLevel + 1})
        {
            label nAnchors = 0;
            for (const label pointi : f)
            {
                nAnchors += (pointLevel[pointi] <= level);
            }
            if (nAnchors >= 3)
            {
                return level;
            }
        }
        return -1;
    };

    DynamicList<point> poly;
    vector S;
    point C;
    labelHashSet unsafe;

    for (const label celli : cellsToRefine)
    {
        const label newLevel = cellLevel[celli] + 1;
        bool bad = false;

        // Neighbours that stay see their shared face split
        for (const label facei : cells[celli])
        {
            const label A = anchorLevel(facei);
            if (A < 0 || newLevel <= A)
            {
                continue;
            }

            point Cn;
            bool cellIsOwner = (own[facei] == celli);
            if (facei < nInternalFaces)
            {
                const label nbr = cellIsOwner ? nei[facei] : own[facei];
                if (refining[nbr])
                {
                    continue;
                }
                Cn = Cc[nbr];
            }
            else
            {
                const label bFacei = facei - nInternalFaces;
                if
                (
                    !patches[patches.whichPatch(facei)].coupled()
                 || nbrRefining[bFacei]
                )
                {
                    continue;
                }
                Cn = nbrCc[bFacei];
            }

            const face& f = faces[facei];
            forAll(f, fp)
            {
                if (pointLevel[f[fp]] > A)
                {
                    continue;
                }
                splitFacePolygon(f, pts, pointLevel, A, fp, Cf[facei], poly);
                polygonGeometry(poly, S, C);
                const scalar pyr =
                    cellIsOwner ? (S & (Cn - C)) : (S & (C - Cn));
                if (pyr/3 < -SMALL)
                {
                    bad = true;
                    break;
                }
            }
            if (bad)
            {
                break;
            }
        }

        // Children, as polyhedralRefinement builds them: one per anchor,
        // made of its parts of the cell's faces and of the faces through the
        // cell centre at each edge mid point
        if (!bad)
        {
            bad = !childrenValid(celli, poly);
        }

        if (bad)
        {
            unsafe.insert(celli);
        }
    }

    return unsafe.sortedToc();
}


// ************************************************************************* //
