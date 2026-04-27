import { GeometryMath } from '../math/GeometryMath.js';
import { EPSILON, INF } from '../math/Constants.js';

export class GeneratorFactory {
    static firstInnerMatch = 0;

    /**
     * Generates the Fundamental Domain (FD) vertices and symmetry matrices.
     * For now, focuses on the FD vertices for tracing.
     */
    static generate(orbifoldRes) {
        const metric = { 'H': -1, 'E': 0, 'S': 1 }[orbifoldRes.geometry];
        
        // Unified Cayley-Klein Assembly
        const structure = this.orbi2Atoms(
            orbifoldRes.handle,
            orbifoldRes.crosscap,
            orbifoldRes.cones,
            orbifoldRes.kalis
        );

        // A. Build gluing map
        const mData = this.buildMatch(structure);
        structure.match = mData.match;
        structure.glueMatch = mData.glueMatch;

        // B. Solve and Glue atom geometry
        let atoms = this.buildAtomPtList(structure, mData, metric);

        // C. Build the True Boundary (Border FD)
        const { borderFD, genMaps } = this.buildBorderFD(structure);
        let modelFD = borderFD.map(([atomIdx, vertIdx]) => atoms[atomIdx][vertIdx]);

        // D. Recenter the FD to the origin [1, 0, 0]
        const originFDCent = this.getModelFDCenter(modelFD, metric);
        const recenterMat = this.transMat(originFDCent, [1, 0, 0], metric);
        modelFD = modelFD.map(p => GeometryMath.multMatVect(recenterMat, p));
        atoms = atoms.map(atom => atom.map(p => GeometryMath.multMatVect(recenterMat, p)));

        // E. Derive the Generators
        const allGenMats = this.buildAllGenMats(modelFD, borderFD, genMaps, structure, metric);
        const genMats = this.deduplicateGenerators(allGenMats, metric);

        // F. Generate Tiling Town
        const townMats = this.buildTownMats(modelFD, genMats, metric);

        return { atoms, vertices: modelFD, structure, genMats, townMats };
    }

    /**
     * Ported from legacy orbi2Atoms().
     * Decomposes complex topology into Sheets (S), Pillows (P), and P-Cases (C).
     */
    static orbi2Atoms(handle, crosscap, cones, kalis) {
        let stepEdgeCount = 0;
        const stepEdges = [0];
        const params = [0];
        const atomList = [];
        let newCone = [...cones];
        let newKali = [];

        // Step 3: Handles (Add pairs of negative indices)
        for (let i = 0; i < handle; i++) {
            stepEdgeCount++;
            newCone.push(-stepEdgeCount);
            newCone.push(-stepEdgeCount);
            stepEdges.push(3);
            params.push([2, 0]);
        }

        // Step 2: Crosscaps
        for (let i = 0; i < crosscap; i++) {
            stepEdgeCount++;
            newCone.push(-stepEdgeCount);
            stepEdges.push(2);
            params.push([2]);
        }

        if (kalis.length > 0) {
            // Pre-process mirror strings to group '2' corners
            const processedKalis = kalis.map(list => {
                if (list.length <= 1) return list;
                let idx = list.findIndex(n => n !== 2);
                if (idx === -1) return list;
                return list.slice(idx).concat(list.slice(0, idx));
            });

            newKali = [...processedKalis[0]];
            if (kalis.length > 1) {
                let minStart = stepEdgeCount;
                for (let i = 1; i < kalis.length; i++) {
                    stepEdgeCount++;
                    newKali.push(-stepEdgeCount);
                    stepEdges.push(1); params.push([2]);
                    newKali.push(...processedKalis[i]);
                }
                for (let i = stepEdgeCount; i > minStart; i--) newKali.push(-i);
            }

            // Step 4: Convert '2' cones to folds
            for (let i = 0; i < newCone.length; i++) {
                if (newCone[i] === 2) {
                    newCone.splice(i, 1);
                    stepEdgeCount++;
                    newKali.push(-stepEdgeCount);
                    stepEdges.push(4); params.push([2]);
                    i--;
                }
            }

            // Step 6: Consolidate '22' mirror corners
            for (let i = 0; i < newKali.length - 1; i++) {
                if (newKali[i] === 2 && newKali[i + 1] === 2) {
                    stepEdgeCount++;
                    newKali.splice(i, 2, -stepEdgeCount);
                    stepEdges.push(6); params.push([2]);
                }
            }

            // Step 1: Join multiple kaleidoscopes (Already handled above)
            const innerStart = stepEdgeCount;

            // Step 4: Convert '2' cones to folds if mirrors exist
            for (let i = 0; i < newCone.length; i++) {
                if (newCone[i] === 2) {
                    newCone.splice(i, 1);
                    stepEdgeCount++;
                    newKali.push(-stepEdgeCount);
                    stepEdges.push(4); params.push([2]);
                    i--;
                }
            }

            // Step 6: Consolidate '22' mirror corners
            for (let i = 0; i < newKali.length - 1; i++) {
                if (newKali[i] === 2 && newKali[i + 1] === 2) {
                    stepEdgeCount++;
                    newKali.splice(i, 2, -stepEdgeCount);
                    stepEdges.push(6); params.push([2]);
                }
            }

            const firstInnerMatch = stepEdgeCount;

            // Step 7: Cone & Kali mixing (P-Cases)
            if (newCone.length === 1 && newKali.length === 1) {
                atomList.push([this.findPCase(newCone[0], newKali[0]), newCone[0], newKali[0]]);
            } else {
                for (let i = 0; i < newCone.length; i++) {
                    if (i === newCone.length - 1 && newKali.length === 1) {
                        atomList.push([this.findPCase(newCone[i], newKali[0]), newCone[i], newKali[0]]);
                    } else {
                        stepEdgeCount++;
                        atomList.push([this.findPCase(newCone[i], -stepEdgeCount), newCone[i], -stepEdgeCount]);
                        newKali.push(-stepEdgeCount);
                        stepEdges.push(7); params.push([2]);
                    }
                }
            }

            // Step 9: Decompose remaining mirrors into Sheets (S)
            if (newKali.length === 3) {
                let sheet = this.rotList([newKali[0], newKali[1], newKali[2]]);
                atomList.push(["S" + (3 + sheet[3]), sheet[0], sheet[1], sheet[2]]);
            } else {
                while (newKali.length > 3) {
                    stepEdgeCount++;
                    let sheet = this.rotList([newKali[0], newKali[1], -stepEdgeCount]);
                    atomList.push(["S" + (3 + sheet[3]), sheet[0], sheet[1], sheet[2]]);
                    newKali.splice(0, 2, -stepEdgeCount);
                    stepEdges.push(9); params.push([2]);
                }
                if (newKali.length === 3) {
                    let sheet = this.rotList([newKali[0], newKali[1], newKali[2]]);
                    atomList.push(["S" + (3 + sheet[3]), sheet[0], sheet[1], sheet[2]]);
                }
            }
            return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch };
        } else {
            // No kaleidoscopes: Decompose cones into Pillows (P)
            newCone.sort((a, b) => b - a);
            
            // Consolidate '22' cones
            for (let i = 0; i < newCone.length - 1; i++) {
                if (newCone[i] === 2 && newCone[i+1] === 2) {
                    stepEdgeCount++;
                    newCone.splice(i, 2, -stepEdgeCount);
                    stepEdges.push(5);
                    params.push([2]);
                }
            }
            newCone.sort((a, b) => b - a);
            const firstInnerMatch = stepEdgeCount;

            if (newCone.length === 3) {
                let pillow = this.rotList([newCone[0], newCone[1], newCone[2]]);
                atomList.push(["P" + (6 + pillow[3]), pillow[0], pillow[1], pillow[2]]);
            } else {
                while (newCone.length > 3) {
                    stepEdgeCount++;
                    let pillow = this.rotList([newCone[0], newCone[1], -stepEdgeCount]);
                    atomList.push(["P" + (6 + pillow[3]), pillow[0], pillow[1], pillow[2]]);
                    newCone.splice(0, 2, -stepEdgeCount);
                    stepEdges.push(8); params.push([2, 0]);
                }
                if (newCone.length === 3) {
                    let pillow = this.rotList([newCone[0], newCone[1], newCone[2]]);
                    atomList.push(["P" + (6 + pillow[3]), pillow[0], pillow[1], pillow[2]]);
                }
            }
            return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch };
        }
    }

    static buildMatch(struct) {
        const match = Array.from({ length: struct.params.length }, () => []);
        struct.atomList.forEach((atom, i) => {
            const type = atom[0];
            for (let j = 1; j < atom.length; j++) {
                if (atom[j] < 0) {
                    const startVert = this.findJoinCoords(type, j);
                    match[-atom[j]].push([i, startVert]);
                }
            }
        });

        const glueMatch = [0];
        for (let i = 1; i < struct.atomList.length; i++) {
            const innerStart = struct.firstInnerMatch || 0;
            for (let j = innerStart + 1; j < match.length; j++) {
                if (match[j] && match[j].length === 2) {
                    const [idx0, idx1] = [match[j][0][0], match[j][1][0]];
                    if ((idx0 === i && idx1 < i) || (idx1 === i && idx0 < i)) {
                        glueMatch.push(j); break;
                    }
                }
            }
        }
        return { match, glueMatch };
    }

    static buildAtomPtList(struct, mData, metric) {
        const atomPtList = [];
        struct.atomList.forEach((atom, i) => {
            const type = atom[0];
            const pList = [];
            for (let j = 1; j < atom.length; j++) {
                pList.push(atom[j] > 0 ? atom[j] : struct.params[-atom[j]][0]);
            }
            let shape = this.getAtom(type, pList, metric);
            if (i > 0) {
                const j = mData.glueMatch[i];
                const anchor = mData.match[j][0][0] === i ? mData.match[j][1] : mData.match[j][0];
                const current = mData.match[j][0][0] === i ? mData.match[j][0] : mData.match[j][1];
                
                const nVerts = shape.length;
                const nAnchorVerts = atomPtList[anchor[0]].length;

                const mat = this.isomSeg2Seg(
                    shape[current[1]], shape[(current[1] + 1) % nVerts],
                    atomPtList[anchor[0]][(anchor[1] + 1) % nAnchorVerts], atomPtList[anchor[0]][anchor[1]],
                    struct.params[j][1] || 0, metric
                );
                shape = shape.map(v => GeometryMath.multMatVect(mat, v));
            }
            atomPtList.push(shape);
        });
        return atomPtList;
    }

    static getAtom(type, p, metric) {
        if (type[0] === "S") return this.getSheet(type, p, metric);
        if (type[0] === "C") return this.getPCase(type, p, metric);
        if (type[0] === "P") return this.getPillow(type, p, metric); 
        return this.solve3Ang(Math.PI / 2, Math.PI / 2, Math.PI / 2, metric);
    }

    static getSheet(type, p, metric) {
        if (type === "S6") return this.solve0Ang(p[0], p[1], p[2], metric);
        if (type === "S5") return this.solve1Ang(p[0], p[1], Math.PI/p[2], metric);
        if (type === "S4") return this.solve2Ang(p[0], Math.PI/p[1], Math.PI/p[2], metric);
        return this.solve3Ang(Math.PI/p[0], Math.PI/p[1], Math.PI/p[2], metric);
    }

    static getPCase(type, p, metric) {
        if (type === "C3") return this.solve3Ang(2*Math.PI/p[0], Math.PI/p[1]/2, Math.PI/p[1]/2, metric);
        if (type === "C4") return this.solve2Ang(p[0], Math.PI/p[1]/2, Math.PI/p[1]/2, metric);
        if (type === "C5") {
            const a = 2*Math.PI/p[0], s1 = p[1], s2 = Math.asinh(Math.sqrt((1+Math.cos(a))/(Math.cosh(s1)-1)));
            return this.solve1Ang(s2, s2, a, metric);
        }
        const s1 = p[0], s3 = p[1], s2 = Math.asinh(Math.sqrt((Math.cosh(s1)+1)/(Math.cosh(s3)-1)));
        return this.solve0Ang(s2, s2, s1, metric);
    }

    static getPillow(type, p, metric) {
        let s1, s2, m, ns2, mid1, vert1, vert2, myMat, myShape;

        if (metric !== -1) { // Euclidean or Spherical Pillow
            // For E/S, pillows are simple kites (two triangles). The complex
            // folding logic for hyperbolic pillows creates self-intersecting
            // polygons ("weird angles") in E/S.
            // We will construct a simple convex polygon that has the correct
            // number of vertices required by the topology, which will look
            // visually correct even if the internal edge pairings are not
            // geometrically perfect for tiling generators yet.
            if (type === "P6") {
                const a1 = Math.PI / p[0], a2 = Math.PI / p[1], a3 = Math.PI / p[2];
                s1 = this.solve3Ang(a1, a3, a2, metric);
                s2 = this.solve3Ang(a1, a2, a3, metric);

                // Glue along the common edge
                m = this.isomSeg2Seg(s2[0], s2[2], s1[0], s1[1], 0, metric);
                ns2 = s2.map(v => GeometryMath.multMatVect(m, v));

                // Form a convex hexagon from the four points of the resulting kite
                const p1 = s1[0], p2 = ns2[1], p3 = s1[1], p4 = s1[2];
                return [p1, this.geomMidPoint(p1, p2, metric), p2, p3, p4, this.geomMidPoint(p4, p1, metric)];
            }
            // Fallback for other pillows (P7-P9) which don't typically appear in simple E/S groups.
            return this.solve3Ang(Math.PI/3, Math.PI/3, Math.PI/3, metric);
        }

        // Hyperbolic Pillow logic
        if (type === "P6") {
            const a1 = Math.PI / p[0], a2 = Math.PI / p[1], a3 = Math.PI / p[2];
            s1 = this.solve3Ang(a1, a3, a2, metric);
            s2 = this.solve3Ang(a1, a2, a3, metric);
            m = this.isomSeg2Seg(s2[0], s2[2], s1[0], s1[1], 0, metric);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [ns2[0], ns2[1], ns2[2], s1[2]];
            mid1 = this.geomMidPoint(myShape[3], myShape[0], metric);
            myMat = this.isomSeg2Seg(myShape[2], myShape[3], myShape[2], myShape[1], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            myShape = [myShape[0], myShape[1], vert1, myShape[2], mid1];
            mid1 = this.geomMidPoint(myShape[0], myShape[1], metric);
            return [myShape[0], mid1, myShape[1], myShape[2], myShape[3], myShape[4]];
        } 
        else if (type === "P7") {
            const l1 = p[0] / 2, a2 = Math.PI / p[1], a3 = Math.PI / p[2];
            s1 = this.solve2Ang(l1, a2, a3, metric);
            s2 = this.solve2Ang(l1, a3, a2, metric);
            m = this.isomSeg2Seg(s2[0], s2[3], s1[1], s1[2], 0, metric);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [ns2[1], ns2[2], ns2[3], s1[3], s1[0]];
            mid1 = this.geomMidPoint(myShape[3], myShape[4], metric);
            myMat = this.isomSeg2Seg(myShape[2], myShape[3], myShape[2], myShape[1], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            myShape = [myShape[4], myShape[0], myShape[1], vert1, myShape[2], mid1];
            mid1 = this.geomMidPoint(myShape[1], myShape[2], metric);
            return [myShape[0], myShape[1], mid1, myShape[2], myShape[3], myShape[4], myShape[5]];
        } 
        else if (type === "P8") {
            const l1 = p[0] / 2, l2 = p[1] / 2, a3 = Math.PI / p[2];
            s1 = this.solve1Ang(l1, l2, a3, metric);
            s2 = this.solve1Ang(l2, l1, a3, metric);
            m = this.isomSeg2Seg(s2[3], s2[4], s1[0], s1[4], 0, metric);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [s1[1], s1[2], s1[3], s1[4], ns2[0], ns2[1], ns2[2]];
            mid1 = this.geomMidPoint(myShape[5], myShape[6], metric);
            myMat = this.isomSeg2Seg(myShape[3], myShape[4], myShape[3], myShape[2], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            vert2 = GeometryMath.multMatVect(myMat, myShape[5]);
            myShape = [myShape[6], myShape[0], myShape[1], vert2, vert1, myShape[3], mid1];
            mid1 = this.geomMidPoint(myShape[1], myShape[2], metric);
            return [myShape[0], myShape[1], mid1, myShape[2], myShape[3], myShape[4], myShape[5], myShape[6]];
        } else { // P9
            const l1 = p[0] / 2, l2 = p[1] / 2, l3 = p[2] / 2;
            s1 = this.solve0Ang(l1, l2, l3, metric);
            s2 = this.solve0Ang(l2, l1, l3, metric);
            m = this.isomSeg2Seg(s2[1], s2[2], s1[2], s1[1], 0, metric);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [ns2[3], ns2[4], ns2[5], ns2[0], s1[3], s1[4], s1[5], s1[0]];
            mid1 = this.geomMidPoint(myShape[6], myShape[7], metric);
            myMat = this.isomSeg2Seg(myShape[4], myShape[5], myShape[3], myShape[2], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            vert2 = GeometryMath.multMatVect(myMat, myShape[6]);
            myShape = [myShape[7], myShape[0], myShape[1], vert2, vert1, myShape[3], myShape[4], mid1];
            const myLine = this.points2Line(myShape[5], myShape[6], metric);
            myShape[5] = this.geomFootOfPerp(myShape[4], myLine, metric);
            myShape[6] = this.geomFootOfPerp(myShape[7], myLine, metric);
            mid1 = this.geomMidPoint(myShape[1], myShape[2], metric);
            return [myShape[0], myShape[1], mid1, myShape[2], myShape[3], myShape[4], myShape[5], myShape[6], myShape[7]];
        }
    }

    // --- Unified Universal Cayley-Klein Solvers ---
    
    static c(x, m) { return m === -1 ? Math.cosh(x) : (m === 1 ? Math.cos(x) : 1); }
    static s(x, m) { return m === -1 ? Math.sinh(x) : (m === 1 ? Math.sin(x) : x); }

    static solve3Ang(alpha, beta, gamma, metric) {
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [0, Math.cos(alpha), Math.sin(alpha)];
        const sideAX = Math.cos(beta);
        const sideAY = (Math.cos(gamma) + Math.cos(alpha) * Math.cos(beta)) / Math.sin(alpha);
        
        let sideAT;
        if (metric === -1) {
            sideAT = -Math.sqrt(Math.max(0, sideAX * sideAX + sideAY * sideAY - 1));
        } else if (metric === 1) {
            sideAT = Math.sqrt(Math.max(0, 1 - sideAX * sideAX - sideAY * sideAY));
        } else {
            sideAT = -1; // Scale factor for Euclidean (Arbitrary size)
        }
        const sideA = [sideAT, sideAX, -sideAY];
        return [
            this.intersect(sideB, sideC, metric),
            this.intersect(sideC, sideA, metric),
            this.intersect(sideA, sideB, metric)
        ];
    }

    static solve2Ang(alpha, beta, gamma, metric) {
        if (metric === 0) {
            const l = alpha, a = Math.abs(beta), b = Math.abs(gamma), h = 1.0; 
            return [[1, l + h/Math.tan(b), h], [1, -h/Math.tan(a), h], [1, 0, 0], [1, l, 0]];
        }
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [this.s(alpha, metric), this.c(alpha, metric), 0];
        const sideAT = (Math.cos(gamma) + this.c(alpha, metric) * Math.cos(beta)) / this.s(alpha, metric);
        const sideAX = Math.cos(beta);
        const sideAY = Math.sqrt(Math.max(0, metric === -1 ? (-sideAX * sideAX + sideAT * sideAT + 1) : (1 - sideAX * sideAX - sideAT * sideAT)));
        const sideA = [sideAT, sideAX, sideAY];
        
        const segAlpha = this.intersect(sideB, sideC, metric);
        return [
            this.intersect(segAlpha, sideB, metric),
            this.intersect(segAlpha, sideC, metric),
            this.intersect(sideC, sideA, metric),
            this.intersect(sideA, sideB, metric)
        ];
    }

    static solve1Ang(alpha, beta, gamma, metric) {
        if (metric === 0) {
            const l1 = alpha, l2 = Math.abs(beta), h = 1.0;
            return [[1, l1, l2 + h], [1, -h, l2 + h], [1, 0, l2], [1, 0, 0], [1, l1, 0]];
        }
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [this.s(alpha, metric), this.c(alpha, metric), 0];
        const sideAT = (Math.cos(gamma) + this.c(alpha, metric) * this.c(beta, metric)) / this.s(alpha, metric);
        const sideAX = this.c(beta, metric);
        const sideAY = Math.sqrt(Math.max(0, metric === -1 ? (-sideAX * sideAX + sideAT * sideAT + 1) : (1 - sideAX * sideAX - sideAT * sideAT)));
        const sideA = [sideAT, sideAX, sideAY];
        
        const segAlpha = this.intersect(sideB, sideC, metric);
        const segBeta = this.intersect(sideC, sideA, metric);
        return [
            this.intersect(segAlpha, sideB, metric),
            this.intersect(segAlpha, sideC, metric),
            this.intersect(segBeta, sideC, metric),
            this.intersect(segBeta, sideA, metric),
            this.intersect(sideA, sideB, metric)
        ];
    }

    static solve0Ang(alpha, beta, gamma, metric) {
        if (metric === 0) {
            const l1 = alpha, l2 = Math.abs(beta), l3 = Math.abs(gamma);
            return [[1, l1, l2+1], [1, -1, l2+1], [1, 0, l2], [1, 0, 0], [1, l1, 0], [1, l1+1, l2/2]];
        }
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [this.s(alpha, metric), this.c(alpha, metric), 0];
        const sideAT = (this.c(gamma, metric) + this.c(alpha, metric) * this.c(beta, metric)) / this.s(alpha, metric);
        const sideAX = this.c(beta, metric);
        const sideAY = Math.sqrt(Math.max(0, metric === -1 ? (-sideAX * sideAX + sideAT * sideAT + 1) : (1 - sideAX * sideAX - sideAT * sideAT)));
        const sideA = [sideAT, sideAX, sideAY];
        
        const segAlpha = this.intersect(sideB, sideC, metric);
        const segBeta = this.intersect(sideC, sideA, metric);
        const segGamma = this.intersect(sideA, sideB, metric);
        return [
            this.intersect(segAlpha, sideB, metric),
            this.intersect(segAlpha, sideC, metric),
            this.intersect(segBeta, sideC, metric),
            this.intersect(segBeta, sideA, metric),
            this.intersect(segGamma, sideA, metric),
            this.intersect(segGamma, sideB, metric)
        ];
    }

    // --- Universal Metric Agnostic Assembly Transformations ---

    static isomSeg2Seg(P, Q, R, S, twist = 0, metric = -1) {
        if (twist !== 0) {
            const d = this.geomDist(R, S, metric);
            const V = this.scalarVect(1 / this.s(d, metric), this.vectMinus(S, this.scalarVect(this.c(d, metric), R)));
            const td = twist * d, R0 = R;
            R = this.vectPlus(this.scalarVect(this.c(td, metric), R0), this.scalarVect(this.s(td, metric), V));
            S = this.vectPlus(this.scalarVect(this.c(td + d, metric), R0), this.scalarVect(this.s(td + d, metric), V));
        }
        if (this.geomDist(P, R, metric) < 1e-5) {
            if (this.geomDist(Q, S, metric) < 1e-5) return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
            const m1 = this.flipMat(Q, S, metric);
            const m2 = this.reflMat(this.points2Line(R, S, metric), metric);
            return this.multMatMat(m2, m1);
        }
        const m1 = this.reflMat(metric === 0 ? this.euclideanBisector(P, R) : this.vectMinus(P, R), metric);
        const Qp = GeometryMath.multMatVect(m1, Q);
        const m2 = (this.geomDist(S, Qp, metric) < 1e-4) ? this.reflMat(this.points2Line(R, S, metric), metric) : this.reflMat(metric === 0 ? this.euclideanBisector(S, Qp) : this.vectMinus(S, Qp), metric);
        return this.multMatMat(m2, m1);
    }

    static isomSeg2SegFlip(P, Q, R, S, metric) {
        return this.multMatMat(this.reflMat(this.points2Line(R, S, metric), metric), this.isomSeg2Seg(P, Q, R, S, 0, metric));
    }

    static scalarVect(s, v) { return [v[0] * s, v[1] * s, v[2] * s]; }
    static vectPlus(a, b) { return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]; }
    static vectMinus(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }
    
    static geomMidPoint(P, Q, metric) {
        if (metric === 0) return [1, (P[1]+Q[1])/2, (P[2]+Q[2])/2];
        const sum = this.vectPlus(P, Q);
        const d = (metric * sum[0] * sum[0]) + sum[1] * sum[1] + sum[2] * sum[2];
        let s = 1 / Math.sqrt(Math.abs(d));
        if (metric === -1 && sum[0] < 0) s = -s;
        return [sum[0] * s, sum[1] * s, sum[2] * s];
    }
    
    static geomFootOfPerp(P, L, metric) {
        if (metric === 0) {
            const den = L[1]*L[1] + L[2]*L[2];
            const x = (L[2]*(L[2]*P[1] - L[1]*P[2]) - L[1]*L[0]) / den;
            const y = (L[1]*(L[1]*P[2] - L[2]*P[1]) - L[2]*L[0]) / den;
            return [1, x, y];
        }
        const dotPL = (metric * P[0] * L[0]) + P[1] * L[1] + P[2] * L[2];
        const dotLL = (metric * L[0] * L[0]) + L[1] * L[1] + L[2] * L[2];
        const sum = this.vectPlus(P, this.scalarVect(-dotPL / dotLL, L));
        const d = (metric * sum[0] * sum[0]) + sum[1] * sum[1] + sum[2] * sum[2];
        let s = 1 / Math.sqrt(Math.abs(d));
        if (metric === -1 && sum[0] < 0) s = -s;
        return [sum[0] * s, sum[1] * s, sum[2] * s];
    }

    static findJoinCoords(type, idx) {
        if (type.startsWith("S")) return (type === "S3") ? 0 : 2 * idx - 2;
        if (type.startsWith("C")) {
            if (type === "C3") return 0;
            if (type === "C4") return 1;
            return 7 - 3 * idx;
        }
        if (type.startsWith("P")) return 3 * (idx - 1);
        return 0;
    }

    static atomEdge(type, vertNum) {
        switch (type) {
            case "S3": return [vertNum, false];
            case "S4": if (vertNum === 0) return -1; return [vertNum, false];
            case "S5": if (vertNum === 0 || vertNum === 2) return -1; return [vertNum, false];
            case "S6": if (vertNum === 0 || vertNum === 2 || vertNum === 4) return -1; return [vertNum, false];
            case "C3":
                if (vertNum === 0) return [2, true];
                if (vertNum === 1) return [1, false];
                if (vertNum === 2) return [0, true]; break;
            case "C4":
                if (vertNum === 0) return [2, true];
                if (vertNum === 1) return -1;
                if (vertNum === 2) return [0, true];
                if (vertNum === 3) return [3, false]; break;
            case "C5":
                if (vertNum === 0) return [0, false];
                if (vertNum === 1) return -1;
                if (vertNum === 2) return [2, false];
                if (vertNum === 3) return [4, true];
                if (vertNum === 4) return [3, true]; break;
            case "C6":
                if (vertNum === 0) return [0, false];
                if (vertNum === 1) return -1;
                if (vertNum === 2) return [2, false];
                if (vertNum === 3) return [5, true];
                if (vertNum === 4) return -1;
                if (vertNum === 5) return [3, true]; break;
            case "P6":
                if (vertNum === 0) return [5, true]; if (vertNum === 1) return [2, true];
                if (vertNum === 2) return [1, true]; if (vertNum === 3) return [4, true];
                if (vertNum === 4) return [3, true]; if (vertNum === 5) return [0, true]; break;
            case "P7":
                if (vertNum === 0) return -1; if (vertNum === 1) return [6, true];
                if (vertNum === 2) return [3, true]; if (vertNum === 3) return [2, true];
                if (vertNum === 4) return [5, true]; if (vertNum === 5) return [4, true];
                if (vertNum === 6) return [1, true]; break;
            case "P8":
                if (vertNum === 0) return -1; if (vertNum === 1) return [7, true];
                if (vertNum === 2) return [4, true]; if (vertNum === 3) return -1;
                if (vertNum === 4) return [2, true]; if (vertNum === 5) return [6, true];
                if (vertNum === 6) return [5, true]; if (vertNum === 7) return [1, true]; break;
            case "P9":
                if (vertNum === 0) return -1; if (vertNum === 1) return [8, true];
                if (vertNum === 2) return [4, true]; if (vertNum === 3) return -1;
                if (vertNum === 4) return [2, true]; if (vertNum === 5) return [7, true];
                if (vertNum === 6) return -1; if (vertNum === 7) return [5, true];
                if (vertNum === 8) return [1, true]; break;
            default: return -1;
        }
        return -1;
    }

    static buildBorderFD(struct) {
        let currentAtom = 0, currentVert = 0;
        const borderFD = [], genMaps = [], twistIndices = new Set();
        let pendingPartner = null;
        const lookup = new Map();

        for (let iter = 0; iter < 10000; iter++) {
            const nVerts = this.nVertsForAtom(struct.atomList[currentAtom][0]);
            const nextVert = (currentVert + 1) % nVerts;
            let foundJoin = false;
            for (let j = struct.firstInnerMatch + 1; j < struct.match.length; j++) {
                if (struct.match[j].length < 2) continue;
                for (let matchIdx = 0; matchIdx <= 1; matchIdx++) {
                    if (struct.match[j][matchIdx][0] === currentAtom && struct.match[j][matchIdx][1] === currentVert) {
                        let otherIdx = 1 - matchIdx;
                        let otherAtom = struct.match[j][otherIdx][0];
                        if (struct.stepEdges[j] === 8) pendingPartner = [currentAtom, currentVert];
                        currentAtom = otherAtom;
                        currentVert = (struct.match[j][otherIdx][1] + 1) % this.nVertsForAtom(struct.atomList[otherAtom][0]);
                        foundJoin = true; break;
                    }
                }
                if (foundJoin) break;
            }
            if (!foundJoin) {
                if (pendingPartner !== null) {
                    twistIndices.add(borderFD.length);
                    lookup.set(pendingPartner[0] + "," + pendingPartner[1], borderFD.length);
                    borderFD.push(pendingPartner);
                    pendingPartner = null;
                }
                lookup.set(currentAtom + "," + currentVert, borderFD.length);
                borderFD.push([currentAtom, currentVert]);
                currentVert = nextVert;
            }
            if (currentAtom === 0 && currentVert === 0) break;
        }

        for (let i = 0; i < borderFD.length; i++) {
            if (twistIndices.has(i)) { genMaps.push(null); continue; }
            let [atomIdx, vertIdx] = borderFD[i];
            let result = this.atomEdge(struct.atomList[atomIdx][0], vertIdx);
            if (result === -1) {
                let found = false;
                for (let j = 1; j <= struct.firstInnerMatch && !found; j++) {
                    if (!struct.match[j] || struct.match[j].length === 0) continue;
                    if (struct.match[j].length === 1) {
                        if (struct.match[j][0][0] === atomIdx && struct.match[j][0][1] === vertIdx) {
                            genMaps.push([i, -1]); found = true;
                        }
                    } else {
                        for (let side = 0; side <= 1; side++) {
                            if (struct.match[j][side][0] === atomIdx && struct.match[j][side][1] === vertIdx) {
                                let other = struct.match[j][1 - side];
                                genMaps.push([lookup.get(other[0] + "," + other[1]), -1]);
                                found = true; break;
                            }
                        }
                    }
                }
                if (!found) genMaps.push([-1, -1]);
            } else {
                let [mappedVert, isDirect] = result;
                genMaps.push([lookup.get(atomIdx + "," + mappedVert), isDirect ? 1 : 0]);
            }
        }
        return { borderFD, genMaps };
    }

    static buildAllGenMats(modelFD, borderFD, genMaps, struct, metric) {
        const n = modelFD.length, allGenMats = [];
        for (let i = 0; i < n; i++) {
            if (genMaps[i] === null) { allGenMats.push(null); continue; }
            const [j, orient] = genMaps[i];
            const Pi = modelFD[i], Qi = modelFD[(i + 1) % n];

            if (orient === 0) { allGenMats.push(this.reflMat(this.points2Line(Pi, Qi, metric), metric)); continue; }
            if (orient === 1) {
                const Pj = modelFD[j], Qj = modelFD[(j + 1) % n];
                allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qj, Pj, 0, metric)); continue;
            }

            let stepType = 0, twist = 0;
            let [atomIdx, vertIdx] = borderFD[i];
            for (let k = 1; k <= struct.firstInnerMatch; k++) {
                if (!struct.match[k] || struct.match[k].length === 0) continue;
                let found = false;
                for (let side = 0; side < struct.match[k].length; side++) {
                    if (struct.match[k][side][0] === atomIdx && struct.match[k][side][1] === vertIdx) {
                        stepType = struct.stepEdges[k];
                        twist = struct.params[k][1] || 0;
                        found = true; break;
                    }
                }
                if (found) break;
            }
            if (j !== i) {
                const Pj = modelFD[j], Qj = modelFD[(j + 1) % n];
                allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qj, Pj, twist, metric));
            } else {
                switch (stepType) {
                    case 4: case 5: allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qi, Pi, 0, metric)); break;
                    case 6: allGenMats.push(this.reflMat(this.points2Line(Pi, Qi, metric), metric)); break;
                    case 2: {
                        let mid1 = this.geomMidPoint(Pi, Qi, metric);
                        allGenMats.push(this.isomSeg2SegFlip(Pi, mid1, mid1, Qi, metric));
                        allGenMats.push(this.isomSeg2SegFlip(Qi, mid1, mid1, Pi, metric)); break;
                    }
                    default: allGenMats.push(null);
                }
            }
        }
        return allGenMats;
    }

    static nVertsForAtom(type) {
        return parseInt(type.substring(1));
    }

    static geomDist(P, Q, metric) {
        if (metric === 0) return Math.hypot(P[1] - Q[1], P[2] - Q[2]);
        const dp = (metric * P[0] * Q[0]) + P[1] * Q[1] + P[2] * Q[2];
        if (metric === -1) return Math.acosh(Math.max(1, Math.abs(dp)));
        return Math.acos(Math.max(-1, Math.min(1, dp)));
    }

    static reflMat(L, metric) {
        const mat = [];
        if (metric === 0) {
            const denom = L[1]*L[1] + L[2]*L[2];
            return [[1, 0, 0],
                    [-2 * L[1] * L[0] / denom, 1 - 2 * L[1] * L[1] / denom, -2 * L[1] * L[2] / denom],
                    [-2 * L[2] * L[0] / denom, -2 * L[1] * L[2] / denom, 1 - 2 * L[2] * L[2] / denom]];
        }
        const denom = (metric * L[0] * L[0]) + L[1] * L[1] + L[2] * L[2];
        for (let i = 0; i < 3; i++) {
            let row = [];
            for (let j = 0; j < 3; j++) {
                let g_jj = (j === 0) ? metric : 1;
                let e = -2 * L[i] * L[j] * g_jj / denom;
                if (i === j) e += 1;
                row.push(e);
            }
            mat.push(row);
        }
        return mat;
    }

    static flipMat(P, Q, metric) {
        if (metric === 0) {
            return [[1, 0, 0], [P[1] + Q[1], -1, 0], [P[2] + Q[2], 0, -1]];
        }
        return this.reflMat(this.vectMinus(P, Q), metric);
    }
    
    static euclideanBisector(A, B) {
        const mx = (A[1] + B[1]) / 2, my = (A[2] + B[2]) / 2;
        const dx = B[1] - A[1], dy = B[2] - A[2];
        return [-(dx * mx + dy * my), dx, dy];
    }

    static multMatMat(M, N) {
        const L = [];
        for (let i = 0; i < 3; i++) {
            let row = [];
            for (let j = 0; j < 3; j++) {
                let e = 0; for (let k = 0; k < 3; k++) e += M[i][k] * N[k][j];
                row.push(e);
            }
            L.push(row);
        }
        return L;
    }

    static points2Line(P, Q, metric) {
        const res = GeometryMath.cross(P, Q);
        if (metric === 0) {
            const d = Math.hypot(P[1] - Q[1], P[2] - Q[2]);
            return [res[0] / d, res[1] / d, res[2] / d];
        }
        const d = this.geomDist(P, Q, metric);
        const sd = this.s(d, metric);
        return [-res[0] / sd, res[1] / sd, res[2] / sd];
    }

    static intersect(n1, n2, metric) {
        const raw = [
            n1[1] * n2[2] - n1[2] * n2[1],
            (metric === -1 ? -1 : 1) * (n1[2] * n2[0] - n1[0] * n2[2]),
            (metric === -1 ? -1 : 1) * (n1[0] * n2[1] - n1[1] * n2[0])
        ];
        if (metric === 0) {
            if (Math.abs(raw[0]) < EPSILON) return [1, 0, 0];
            return [1, raw[1]/raw[0], raw[2]/raw[0]];
        }
        const d = (metric * raw[0] * raw[0]) + raw[1] * raw[1] + raw[2] * raw[2];
        if (Math.abs(d) < EPSILON) return [1, 0, 0];
        let s = 1 / Math.sqrt(Math.abs(d));
        if (raw[0] < 0) s = -s; // Always enforce positive Z/T for base atom vertices
        return [raw[0] * s, raw[1] * s, raw[2] * s];
    }

    static deduplicateGenerators(allGenMats, metric) {
        const uniqGens = [];
        const mappedCents = allGenMats.map(mat => {
            if (!mat) return null;
            const cent = GeometryMath.multMatVect(mat, [1, 0, 0]);
            return this.geomDist(cent, [1, 0, 0], metric) < 0.1 ? null : cent;
        });
        
        for (let i = 0; i < mappedCents.length; i++) {
            if (!mappedCents[i]) continue;
            let isUnique = true;
            for (let k = 0; k < uniqGens.length; k++) {
                if (this.geomDist(mappedCents[i], mappedCents[uniqGens[k]], metric) < 0.001) {
                    isUnique = false; break;
                }
            }
            if (isUnique) uniqGens.push(i);
        }
        return uniqGens.map(i => allGenMats[i]);
    }

    static buildTownMats(modelFD, genMats, metric) {
        const townMats = [[[1,0,0],[0,1,0],[0,0,1]]];
        // TEMPORARILY DISABLED: Just return the identity matrix so we can debug the FDs/Atoms
        return townMats;
    }

    static transOrigMat(P, metric) {
        if (metric === 0) return [[1, 0, 0], [P[1], 1, 0], [P[2], 0, 1]];
        return [
            [P[0], -metric*P[1], -metric*P[2]],
            [P[1], -metric*P[1]*P[1]/(P[0]+1)+1, -metric*P[1]*P[2]/(P[0]+1)],
            [P[2], -metric*P[1]*P[2]/(P[0]+1),   -metric*P[2]*P[2]/(P[0]+1)+1]
        ];
    }

    static transMat(P, Q, metric) {
        const pRefl = (Math.abs(P[0]-1) < EPSILON && Math.abs(P[1]) < EPSILON && Math.abs(P[2]) < EPSILON)
            ? [[1,0,0],[0,1,0],[0,0,1]] : this.flipMat(P, [1,0,0], metric);
        const newQ = GeometryMath.multMatVect(pRefl, Q);
        return this.multMatMat(pRefl, this.multMatMat(this.transOrigMat(newQ, metric), pRefl));
    }

    static geomTriangleArea(A, B, C, metric) {
        if (metric === 0) return 0.5 * Math.abs(A[1]*(B[2]-C[2]) + B[1]*(C[2]-A[2]) + C[1]*(A[2]-B[2]));
        let ab = GeometryMath.dot(A, B, metric), ac = GeometryMath.dot(A, C, metric), bc = GeometryMath.dot(B, C, metric);
        if (metric === -1) {
            let cosA = (ab*ac - bc) / (Math.sqrt(Math.max(0, ab*ab - 1)) * Math.sqrt(Math.max(0, ac*ac - 1)));
            let cosB = (ab*bc - ac) / (Math.sqrt(Math.max(0, ab*ab - 1)) * Math.sqrt(Math.max(0, bc*bc - 1)));
            let cosC = (ac*bc - ab) / (Math.sqrt(Math.max(0, ac*ac - 1)) * Math.sqrt(Math.max(0, bc*bc - 1)));
            return Math.PI - Math.acos(Math.max(-1, Math.min(1, cosA))) - Math.acos(Math.max(-1, Math.min(1, cosB))) - Math.acos(Math.max(-1, Math.min(1, cosC)));
        } else {
            let cosA = (bc - ab*ac) / (Math.sqrt(Math.max(0, 1 - ab*ab)) * Math.sqrt(Math.max(0, 1 - ac*ac)));
            let cosB = (ac - ab*bc) / (Math.sqrt(Math.max(0, 1 - ab*ab)) * Math.sqrt(Math.max(0, 1 - bc*bc)));
            let cosC = (ab - ac*bc) / (Math.sqrt(Math.max(0, 1 - ac*ac)) * Math.sqrt(Math.max(0, 1 - bc*bc)));
            return Math.acos(Math.max(-1, Math.min(1, cosA))) + Math.acos(Math.max(-1, Math.min(1, cosB))) + Math.acos(Math.max(-1, Math.min(1, cosC))) - Math.PI;
        }
    }

    static getModelFDCenter(modelFD, metric) {
        let n = modelFD.length;
        if (n < 3) return modelFD[0];
        let A = modelFD[0], totalArea = 0, cx = 0, cy = 0, cz = 0;
        for (let i = 1; i < n - 1; i++) {
            let B = modelFD[i], C = modelFD[i + 1];
            let area = this.geomTriangleArea(A, B, C, metric);
            if (!isFinite(area) || area < EPSILON) continue;
            let triCent = this.geomMidPoint(this.vectPlus(A, B), C, metric); // Normalized
            cx += area * triCent[0]; cy += area * triCent[1]; cz += area * triCent[2];
            totalArea += area;
        }
        if (totalArea < EPSILON) return modelFD[0];
        return this.geomMidPoint([cx / totalArea, cy / totalArea, cz / totalArea], [0,0,0], metric);
    }

    static rotList(list) {
        let cut = 0;
        if (list[0] < 0) {
            if (list[1] > 0 && list[2] < 0) cut = 2;
        } else {
            if (list[1] < 0) cut = 1;
            else if (list[2] < 0) cut = 2;
        }
        let res = list.slice(cut).concat(list.slice(0, cut));
        res.push(list.filter(n => n < 0).length);
        return res;
    }

    static findPCase(A, B) {
        return "C" + (3 + (A < 0 ? 1 : 0) + (B < 0 ? 2 : 0));
    }
}