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
        
        // 1. For E and S, use the simple triangle/polygon solver
        if (metric !== -1) {
            if (orbifoldRes.kalis.length === 1 && orbifoldRes.kalis[0].length === 3) {
                const [p, q, r] = orbifoldRes.kalis[0];
                return { vertices: this.solveTriangle(p, q, r, metric) };
            }
            return { vertices: [] };
        }

        // 2. For Hyperbolic, invoke the full orbi2Atoms logic
        const structure = this.orbi2Atoms(
            orbifoldRes.handle,
            orbifoldRes.crosscap,
            orbifoldRes.cones,
            orbifoldRes.kalis
        );

        // A. Build gluing map
        const mData = this.buildMatch(structure);

        // B. Solve and Glue atom geometry
        const atoms = this.buildAtomPtList(structure, mData);

        return { atoms: atoms, vertices: atoms.flat(), structure };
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

    static buildAtomPtList(struct, mData) {
        const atomPtList = [];
        struct.atomList.forEach((atom, i) => {
            const type = atom[0];
            const pList = [];
            for (let j = 1; j < atom.length; j++) {
                pList.push(atom[j] > 0 ? atom[j] : struct.params[-atom[j]][0]);
            }
            let shape = this.getAtom(type, pList);
            if (i > 0) {
                const j = mData.glueMatch[i];
                const anchor = mData.match[j][0][0] === i ? mData.match[j][1] : mData.match[j][0];
                const current = mData.match[j][0][0] === i ? mData.match[j][0] : mData.match[j][1];
                
                // Correctly resolve vertex counts for topological indices
                const type = struct.atomList[i][0];
                const anchorType = struct.atomList[anchor[0]][0];
                const nVerts = shape.length;
                const nAnchorVerts = atomPtList[anchor[0]].length;

                const mat = this.hIsomSeg2Seg(
                    shape[current[1]], shape[(current[1] + 1) % nVerts],
                    atomPtList[anchor[0]][(anchor[1] + 1) % nAnchorVerts], atomPtList[anchor[0]][anchor[1]],
                    struct.params[j][1] || 0
                );
                shape = shape.map(v => GeometryMath.multMatVect(mat, v));
            }
            atomPtList.push(shape);
        });
        return atomPtList;
    }

    static getAtom(type, p) {
        if (type[0] === "S") return this.getSheet(type, p);
        if (type[0] === "C") return this.getPCase(type, p);
        if (type[0] === "P") return this.getPillow(type, p); 
        return this.hSolve3Ang(Math.PI / 2, Math.PI / 2, Math.PI / 2);
    }

    static getSheet(type, p) {
        if (type === "S6") return this.hSolve0Ang(p[0], p[1], p[2]);
        if (type === "S5") return this.hSolve1Ang(p[0], p[1], Math.PI/p[2]);
        if (type === "S4") return this.hSolve2Ang(p[0], Math.PI/p[1], Math.PI/p[2]);
        return this.hSolve3Ang(Math.PI/p[0], Math.PI/p[1], Math.PI/p[2]);
    }

    static getPCase(type, p) {
        if (type === "C3") return this.hSolve3Ang(2*Math.PI/p[0], Math.PI/p[1]/2, Math.PI/p[1]/2);
        if (type === "C4") return this.hSolve2Ang(p[0], Math.PI/p[1]/2, Math.PI/p[1]/2);
        if (type === "C5") {
            const a = 2*Math.PI/p[0], s1 = p[1], s2 = Math.asinh(Math.sqrt((1+Math.cos(a))/(Math.cosh(s1)-1)));
            return this.hSolve1Ang(s2, s2, a);
        }
        const s1 = p[0], s3 = p[1], s2 = Math.asinh(Math.sqrt((Math.cosh(s1)+1)/(Math.cosh(s3)-1)));
        return this.hSolve0Ang(s2, s2, s1);
    }

    static getPillow(type, p) {
        let s1, s2, m, ns2, mid1, vert1, vert2, myMat, myShape;

        if (type === "P6") {
            const a1 = Math.PI / p[0], a2 = Math.PI / p[1], a3 = Math.PI / p[2];
            s1 = this.hSolve3Ang(a1, a3, a2);
            s2 = this.hSolve3Ang(a1, a2, a3);
            m = this.hIsomSeg2Seg(s2[0], s2[2], s1[0], s1[1]);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [ns2[0], ns2[1], ns2[2], s1[2]];
            mid1 = this.hMidPoint(myShape[3], myShape[0]);
            myMat = this.hIsomSeg2Seg(myShape[2], myShape[3], myShape[2], myShape[1]);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            myShape = [myShape[0], myShape[1], vert1, myShape[2], mid1];
            mid1 = this.hMidPoint(myShape[0], myShape[1]);
            return [myShape[0], mid1, myShape[1], myShape[2], myShape[3], myShape[4]];
        } 
        else if (type === "P7") {
            const l1 = p[0] / 2, a2 = Math.PI / p[1], a3 = Math.PI / p[2];
            s1 = this.hSolve2Ang(l1, a2, a3);
            s2 = this.hSolve2Ang(l1, a3, a2);
            m = this.hIsomSeg2Seg(s2[0], s2[3], s1[1], s1[2]);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [ns2[1], ns2[2], ns2[3], s1[3], s1[0]];
            mid1 = this.hMidPoint(myShape[3], myShape[4]);
            myMat = this.hIsomSeg2Seg(myShape[2], myShape[3], myShape[2], myShape[1]);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            myShape = [myShape[4], myShape[0], myShape[1], vert1, myShape[2], mid1];
            mid1 = this.hMidPoint(myShape[1], myShape[2]);
            return [myShape[0], myShape[1], mid1, myShape[2], myShape[3], myShape[4], myShape[5]];
        } 
        else if (type === "P8") {
            const l1 = p[0] / 2, l2 = p[1] / 2, a3 = Math.PI / p[2];
            s1 = this.hSolve1Ang(l1, l2, a3);
            s2 = this.hSolve1Ang(l2, l1, a3);
            m = this.hIsomSeg2Seg(s2[3], s2[4], s1[0], s1[4]);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [s1[1], s1[2], s1[3], s1[4], ns2[0], ns2[1], ns2[2]];
            mid1 = this.hMidPoint(myShape[5], myShape[6]);
            myMat = this.hIsomSeg2Seg(myShape[3], myShape[4], myShape[3], myShape[2]);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            vert2 = GeometryMath.multMatVect(myMat, myShape[5]);
            myShape = [myShape[6], myShape[0], myShape[1], vert2, vert1, myShape[3], mid1];
            mid1 = this.hMidPoint(myShape[1], myShape[2]);
            return [myShape[0], myShape[1], mid1, myShape[2], myShape[3], myShape[4], myShape[5], myShape[6]];
        } else { // P9
            const l1 = p[0] / 2, l2 = p[1] / 2, l3 = p[2] / 2;
            s1 = this.hSolve0Ang(l1, l2, l3);
            s2 = this.hSolve0Ang(l2, l1, l3);
            m = this.hIsomSeg2Seg(s2[1], s2[2], s1[2], s1[1]);
            ns2 = s2.map(v => GeometryMath.multMatVect(m, v));
            myShape = [ns2[3], ns2[4], ns2[5], ns2[0], s1[3], s1[4], s1[5], s1[0]];
            mid1 = this.hMidPoint(myShape[6], myShape[7]);
            myMat = this.hIsomSeg2Seg(myShape[4], myShape[5], myShape[3], myShape[2]);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            vert2 = GeometryMath.multMatVect(myMat, myShape[6]);
            myShape = [myShape[7], myShape[0], myShape[1], vert2, vert1, myShape[3], myShape[4], mid1];
            const myLine = this.points2Line(myShape[5], myShape[6]);
            myShape[5] = this.hFootOfPerp(myShape[4], myLine);
            myShape[6] = this.hFootOfPerp(myShape[7], myLine);
            mid1 = this.hMidPoint(myShape[1], myShape[2]);
            return [myShape[0], myShape[1], mid1, myShape[2], myShape[3], myShape[4], myShape[5], myShape[6], myShape[7]];
        }
    }

    // --- The Four Fundamental Hyperbolic Solvers ---

    static hSolve3Ang(alpha, beta, gamma) {
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [0, Math.cos(alpha), Math.sin(alpha)];
        const sideAX = Math.cos(beta);
        const sideAY = (Math.cos(gamma) + Math.cos(alpha) * Math.cos(beta)) / Math.sin(alpha);
        const sideA = [-Math.sqrt(Math.max(0, sideAX * sideAX + sideAY * sideAY - 1)), sideAX, -sideAY];
        return [
            this.intersect(sideB, sideC, -1),
            this.intersect(sideC, sideA, -1),
            this.intersect(sideA, sideB, -1)
        ];
    }

    static hSolve2Ang(alpha, beta, gamma) {
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [Math.sinh(alpha), Math.cosh(alpha), 0];
        const sideAT = (Math.cos(gamma) + Math.cosh(alpha) * Math.cos(beta)) / Math.sinh(alpha);
        const sideAX = Math.cos(beta);
        const sideA = [sideAT, sideAX, Math.sqrt(Math.max(0, -sideAX * sideAX + sideAT * sideAT + 1))];
        const segAlpha = this.intersect(sideB, sideC, -1);
        return [
            this.intersect(segAlpha, sideB, -1),
            this.intersect(segAlpha, sideC, -1),
            this.intersect(sideC, sideA, -1),
            this.intersect(sideA, sideB, -1)
        ];
    }

    static hSolve1Ang(alpha, beta, gamma) {
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [Math.sinh(alpha), Math.cosh(alpha), 0];
        const sideAT = (Math.cos(gamma) + Math.cosh(alpha) * Math.cosh(beta)) / Math.sinh(alpha);
        const sideAX = Math.cosh(beta);
        const sideA = [sideAT, sideAX, Math.sqrt(Math.max(0, -sideAX * sideAX + sideAT * sideAT + 1))];
        const segAlpha = this.intersect(sideB, sideC, -1);
        const segBeta = this.intersect(sideC, sideA, -1);
        return [
            this.intersect(segAlpha, sideB, -1),
            this.intersect(segAlpha, sideC, -1),
            this.intersect(segBeta, sideC, -1),
            this.intersect(segBeta, sideA, -1),
            this.intersect(sideA, sideB, -1)
        ];
    }

    static hSolve0Ang(alpha, beta, gamma) {
        beta = -beta;
        const sideC = [0, 1, 0];
        const sideB = [Math.sinh(alpha), Math.cosh(alpha), 0];
        const sideAT = (Math.cosh(gamma) + Math.cosh(alpha) * Math.cosh(beta)) / Math.sinh(alpha);
        const sideAX = Math.cosh(beta);
        const sideA = [sideAT, sideAX, Math.sqrt(Math.max(0, -sideAX * sideAX + sideAT * sideAT + 1))];
        const segAlpha = this.intersect(sideB, sideC, -1);
        const segBeta = this.intersect(sideC, sideA, -1);
        const segGamma = this.intersect(sideA, sideB, -1);
        return [
            this.intersect(segAlpha, sideB, -1),
            this.intersect(segAlpha, sideC, -1),
            this.intersect(segBeta, sideC, -1),
            this.intersect(segBeta, sideA, -1),
            this.intersect(segGamma, sideA, -1),
            this.intersect(segGamma, sideB, -1)
        ];
    }

    static hIsomSeg2Seg(P, Q, R, S, twist = 0) {
        if (twist !== 0) {
            const d = this.hDist(R, S);
            const V = this.scalarVect(1/Math.sinh(d), this.vectMinus(S, this.scalarVect(Math.cosh(d), R)));
            const td = twist * d, R0 = R;
            R = this.vectPlus(this.scalarVect(Math.cosh(td), R0), this.scalarVect(Math.sinh(td), V));
            S = this.vectPlus(this.scalarVect(Math.cosh(td + d), R0), this.scalarVect(Math.sinh(td + d), V));
        }
        if (this.hDist(P, R) < 1e-5) {
            if (this.hDist(Q, S) < 1e-5) return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
            const m1 = this.hFlipMat(Q, S);
            const m2 = this.hReflMat(this.points2Line(R, S));
            return this.multMatMat(m2, m1);
        }
        const m1 = this.hReflMat(this.vectMinus(P, R));
        const Qp = GeometryMath.multMatVect(m1, Q);
        const m2 = (this.hDist(S, Qp) < 1e-4) ? this.hReflMat(this.points2Line(R, S)) : this.hReflMat(this.vectMinus(S, Qp));
        return this.multMatMat(m2, m1);
    }

    /**
     * Orientation-reversing isometry mapping segment P→Q to segment R→S.
     * Used for reflections and crosscap gluings.
     */
    static hIsomSeg2SegFlip(P, Q, R, S) {
        return this.multMatMat(this.hReflMat(this.points2Line(R, S)), this.hIsomSeg2Seg(P, Q, R, S));
    }

    static scalarVect(s, v) { return [v[0] * s, v[1] * s, v[2] * s]; }
    static vectPlus(a, b) { return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]; }
    static hMidPoint(P, Q) {
        const sum = this.vectPlus(P, Q);
        const d = -sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2];
        const s = (sum[0] < 0 ? -1 : 1) / Math.sqrt(Math.abs(d));
        return [sum[0] * s, sum[1] * s, sum[2] * s];
    }
    static hFootOfPerp(P, L) {
        const dotPL = -P[0] * L[0] + P[1] * L[1] + P[2] * L[2];
        const dotLL = -L[0] * L[0] + L[1] * L[1] + L[2] * L[2];
        const sum = this.vectPlus(P, this.scalarVect(-dotPL / dotLL, L));
        const d = -sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2];
        const s = (sum[0] < 0 ? -1 : 1) / Math.sqrt(Math.abs(d));
        return [sum[0] * s, sum[1] * s, sum[2] * s];
    }

    static findJoinCoords(type, idx) {
        if (type.startsWith("S") || type.startsWith("C")) return (type === "S3" || type === "C3") ? 0 : 2 * idx - 2;
        if (type.startsWith("P")) return 3 * (idx - 1);
        return 0;
    }

    static nVertsForAtom(type) {
        return parseInt(type.substring(1));
    }

    static hDist(P, Q) {
        let N = Math.abs(-P[0] * Q[0] + P[1] * Q[1] + P[2] * Q[2]);
        return Math.acosh(Math.max(1, N));
    }

    static hReflMat(L) {
        const mat = []; const denom = -L[0] * L[0] + L[1] * L[1] + L[2] * L[2];
        for (let i = 0; i < 3; i++) {
            let row = [];
            for (let j = 0; j < 3; j++) {
                let e = -2 * L[i] * L[j] / denom;
                if (j === 0) e *= -1; if (i === j) e += 1;
                row.push(e);
            }
            mat.push(row);
        }
        return mat;
    }

    static hFlipMat(P, Q) {
        let D = this.vectMinus(P, Q);
        const d = Math.sqrt(Math.abs(-D[0] * D[0] + D[1] * D[1] + D[2] * D[2]));
        D = [D[0] / d, D[1] / d, D[2] / d];
        const mat = [];
        for (let i = 0; i < 3; i++) {
            let row = [];
            for (let j = 0; j < 3; j++) {
                let e = -2 * D[i] * D[j];
                if (j === 0) e *= -1; if (i === j) e += 1;
                row.push(e);
            }
            mat.push(row);
        }
        return mat;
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

    static points2Line(P, Q) {
        const res = GeometryMath.cross(P, Q);
        const d = Math.sinh(this.hDist(P, Q));
        return [-res[0] / d, res[1] / d, res[2] / d];
    }

    static vectMinus(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }

    /**
     * Rotates list so negative indices (step edges) come first.
     * Returns [a, b, c, negativeCount]
     */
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

    static solveTriangle(p, q, r, metric) {
        // Handle topological placeholders (negative values) or INF
        const evalAngle = (n) => {
            if (n === INF) return 0;
            if (n < 0) return Math.PI / 2; // Default right-angle for joins
            return Math.PI / n;
        };

        const a1 = evalAngle(p);
        const a2 = evalAngle(q);
        const a3 = evalAngle(r);

        // Mirror poles (normal vectors)
        // Plane 1: y=0 (Horizontal)
        const n1 = [0, 1, 0];
        // Plane 2: angle a1 from Plane 1
        const n2 = [0, Math.cos(a1), Math.sin(a1)];

        if (metric === 0) { // Euclidean
            // Arbitrary scale for Euclidean triangles (Scale area to roughly 1)
            const s = 1.0;
            const v1 = [1, 0, 0];
            const v2 = [1, s, 0];
            // Solve for v3 using Law of Sines so that interior angles are correct
            const s2 = s * Math.sin(a2) / Math.sin(a3);
            return [v1, v2, [1, s2 * Math.cos(a1), s2 * Math.sin(a1)]];
        }

        // Spherical/Hyperbolic
        const c1 = Math.cos(a1), s1 = Math.sin(a1);
        const c2 = Math.cos(a2);
        const c3 = Math.cos(a3);

        // Find n3 [nt, nx, ny] such that angle(n3, n1) = PI - a2 and angle(n3, n2) = PI - a3
        const nx = -c2;
        const ny = (-c3 - nx * c1) / s1;
        
        // Pole normalization: metric*nt^2 + nx^2 + ny^2 = 1. Avoid div by zero.
        const nt2 = (metric === 0) ? 0 : (1 - nx * nx - ny * ny) / metric;
        const nt = Math.sqrt(Math.max(0, nt2));
        // In Hyperbolic space, poles point 'outward' relative to the manifold
        const n3 = [metric === -1 ? -nt : nt, nx, ny];

        // Vertices are the metric-aware cross products of poles
        const v1 = this.intersect(n1, n2, metric);
        const v2 = this.intersect(n2, n3, metric);
        const v3 = this.intersect(n3, n1, metric);

        return [v1, v2, v3];
    }

    static intersect(n1, n2, metric) {
        // v = n1 x_metric n2 (The point orthogonal to both mirror poles)
        const e = metric;
        const raw = [
            n1[1] * n2[2] - n1[2] * n2[1],
            -e * (n1[0] * n2[2] - n1[2] * n2[0]),
            e * (n1[0] * n2[1] - n1[1] * n2[0])
        ];
        // Normalize back to the manifold sheet (t^2 +/- x^2 +/- y^2 = 1)
        const d = (e * raw[0] * raw[0]) + raw[1] * raw[1] + raw[2] * raw[2];
        if (Math.abs(d) < EPSILON) return [1, 0, 0];
        const s = (raw[0] < 0 ? -1 : 1) / Math.sqrt(Math.abs(d));
        return [raw[0] * s, raw[1] * s, raw[2] * s];
    }
}