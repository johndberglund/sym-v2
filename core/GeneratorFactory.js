import { GeometryMath } from '../math/GeometryMath.js';
import { EPSILON, INF } from '../math/Constants.js';

export class GeneratorFactory {
    static firstInnerMatch = 0;

    /**
     * Generates the Fundamental Domain (FD) vertices and symmetry matrices.
     * For now, focuses on the FD vertices for tracing.
     */
    static generate(orbifoldRes, existingStructure = null) {
        const metric = { 'H': -1, 'E': 0, 'S': 1, 'F': 0, 'R': 0 }[orbifoldRes.geometry];
        
        // Unified Cayley-Klein Assembly
        const structure = existingStructure || this.orbi2Atoms(orbifoldRes, metric);

        if (!structure.atomList || structure.atomList.length === 0) {
            return { atoms: [], vertices: [], structure, genMats: [], yardMats: [] };
        }

        // A. Build gluing map
        const mData = this.buildMatch(structure);
        structure.match = mData.match;
        structure.glueMatch = mData.glueMatch;

        // B. Solve and Glue atom geometry
        let atoms = this.buildAtomPtList(structure, mData, metric);
        let paramPts = this.buildParamPtList(structure, atoms, mData, metric);

        // C. Build the True Boundary (Border FD)
        const { borderFD, genMaps } = this.buildBorderFD(structure);
        let modelFD = borderFD.map(([atomIdx, vertIdx]) => atoms[atomIdx][vertIdx]);

        // D. Recenter the FD to the origin [1, 0, 0]
        const originFDCent = this.getModelFDCenter(modelFD, metric);
        let recenterMat = this.transMat(originFDCent, [1, 0, 0], metric);

        if (orbifoldRes.geometry === 'R') {
            recenterMat = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        } else if (orbifoldRes.geometry === 'F') {
            const str = orbifoldRes.string;
            if (str === '∞*' || str === '2*∞' || str === '*22∞') {
                const tempFD = modelFD.map(p => GeometryMath.multMatVect(recenterMat, p));
                if (tempFD.length >= 4) {
                    const yOff = tempFD[2][2];
                    const shiftMat = [
                        [1, 0, 0],
                        [0, 1, 0],
                        [-yOff, 0, 1]
                    ];
                    recenterMat = this.multMatMat(shiftMat, recenterMat);
                }
            }
        }

        modelFD = modelFD.map(p => GeometryMath.multMatVect(recenterMat, p));
        atoms = atoms.map(atom => atom.map(p => GeometryMath.multMatVect(recenterMat, p)));
        paramPts = paramPts.map((item, idx) => {
            if (!item) return null;
            return [
                idx === 0 ? [1, 0, 0] : GeometryMath.multMatVect(recenterMat, item[0]),
                GeometryMath.multMatVect(recenterMat, item[1]),
                item[2]
            ];
        });

        // Determine Frieze/Rosette infinity edges
        let isInfEdge = new Array(borderFD.length).fill(false);
        if (orbifoldRes.geometry === 'R') {
            for (let i = 0; i < borderFD.length; i++) {
                let [atomIdx, vertIdx] = borderFD[i];
                let atom = structure.atomList[atomIdx];
                let type = atom[0];
                if (type.startsWith("R3") && vertIdx === 0) isInfEdge[i] = true;
            }
        }

        let modelFDFill = [];
        let modelFDSegments = [];
        let n = modelFD.length;
        
        for (let i = 0; i < n; i++) {
            let P = modelFD[i];
            let edgeI = i;
            let edgePrev = (i - 1 + n) % n;
            
            if (isInfEdge[edgeI] || isInfEdge[edgePrev]) {
                if (isInfEdge[edgeI]) {
                    let prevV = modelFD[edgePrev];
                    P = [1, prevV[1] + 1000 * (P[1] - prevV[1]), prevV[2] + 1000 * (P[2] - prevV[2])];
                } else if (isInfEdge[edgePrev]) {
                    let nextV = modelFD[(i + 1) % n];
                    P = [1, nextV[1] + 1000 * (P[1] - nextV[1]), nextV[2] + 1000 * (P[2] - nextV[2])];
                }
            }
            modelFDFill.push(P);
        }

        for (let i = 0; i < n; i++) {
            if (isInfEdge[i]) continue;
            modelFDSegments.push([modelFDFill[i], modelFDFill[(i + 1) % n]]);
        }

        const modelFDCent = this.getModelFDCenter(modelFD, metric);

        // E. Derive the Generators
        const allGenMats = this.buildAllGenMats(modelFD, borderFD, genMaps, structure, metric);
        const genMats = this.deduplicateGenerators(allGenMats, modelFDCent, metric);

        // F. Generate Tiling Yard (immediate neighbors)
        const yardMats = this.buildYardMats(modelFD, genMats, metric);

        // G. Generate Town (all visible FDs on screen via BFS)
        const townMats = this.buildTownMats(modelFD, genMats, modelFDCent, metric);

        return { atoms, vertices: modelFD, structure, genMats, yardMats, townMats, paramPts, modelFDFill, modelFDSegments, modelFDCent };
    }

    /**
     * Ported from legacy orbi2Atoms().
     * Decomposes complex topology into Sheets (S), Pillows (P), and P-Cases (C).
     */
    static orbi2Atoms(orbifoldRes, metric) {
        let handle = orbifoldRes.handle;
        let crosscap = orbifoldRes.crosscap;
        let kalis = orbifoldRes.kalis;
        let isFrieze = orbifoldRes.isFrieze;
        let isRosette = orbifoldRes.isRosette;
        
        let stepEdgeCount = 0;
        let defLen = metric === 0 ? 0.5 : 2.0;
        const stepEdges = [0]; 
        const params = [0]; 
        const atomList = [];
        let newCone = [...orbifoldRes.cones];
        let newKali = [];

        // Step 3: Handles (Add pairs of negative indices)
        for (let i = 0; i < handle; i++) {
            if (metric === 0) {
                // A Euclidean Torus requires 2 independent parameters (width and height)
                stepEdgeCount++; newCone.push(-stepEdgeCount); stepEdges.push(3); params.push([defLen, 0]);
                stepEdgeCount++; newCone.push(-stepEdgeCount); stepEdges.push(3); params.push([defLen, 0]);
            } else {
                stepEdgeCount++;
                newCone.push(-stepEdgeCount);
                newCone.push(-stepEdgeCount);
                stepEdges.push(3);
                params.push([defLen, 0]);
            }
        }

        // Step 2: Crosscaps
        for (let i = 0; i < crosscap; i++) {
            stepEdgeCount++;
            newCone.push(-stepEdgeCount);
            stepEdges.push(2);
            params.push([defLen]);
        }

        if (kalis.length > 0) {
            // Pre-process mirror strings to group '2' corners
            const processedKalis = kalis.map(list => {
                if (list.length <= 1) return list;
                let idx = list.findIndex(n => n !== 2);
                if (idx === -1) return list;
                return list.slice(idx).concat(list.slice(0, idx));
            });

            // Step 1: join mirrors
            newKali = [...processedKalis[0]];
            if (kalis.length > 1) {
                let minStart = stepEdgeCount;
                for (let i = 1; i < kalis.length; i++) {
                    stepEdgeCount++;
                    newKali.push(-stepEdgeCount);
                    stepEdges.push(1); params.push([defLen]);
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
                    stepEdges.push(4); 
                    params.push([defLen]);
                    i--;
                }
            }

            // Step 6: Consolidate '22' mirror corners
            for (let i = 0; i < newKali.length - 1; i++) {
                if (newKali[i] === 2 && newKali[i + 1] === 2) {
                    stepEdgeCount++;
                    newKali.splice(i, 2, -stepEdgeCount);
                    stepEdges.push(6); 
                    params.push([defLen]);
                }
            }

            const firstInnerMatch = stepEdgeCount;
            
            const isRect = isFrieze || (metric === 0 && newCone.every(x => x < 0 || x === 2) && newKali.every(x => x < 0 || x === 2));

            if (isRosette && newCone.length === 0 && newKali.length === 1) {
                stepEdgeCount++;
                stepEdges.push(10); params.push([0.8]);
                atomList.push(["R3_star", newKali[0], -stepEdgeCount]); // *n. Rosette
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }
            // NEW STOP CHECKS FOR E AND S (Kalis):
            if (isRect && newCone.length === 0 && newKali.length === 2) {
                let atom = ["R4K", newKali[0], newKali[1]];
                if (isFrieze) {
                    stepEdgeCount++; stepEdges.push(11); params.push([1.0]); atom.push(-stepEdgeCount);
                    stepEdgeCount++; stepEdges.push(12); params.push([1.0]); atom.push(-stepEdgeCount);
                }
                atomList.push(atom);
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }
            if (isRect && newCone.length === 1 && newKali.length === 0) {
                let atom = ["R4X", newCone[0], undefined];
                if (isFrieze) {
                    stepEdgeCount++; stepEdges.push(11); params.push([1.0]); atom.push(-stepEdgeCount);
                    stepEdgeCount++; stepEdges.push(12); params.push([1.0]); atom.push(-stepEdgeCount);
                }
                atomList.push(atom);
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }
            if (metric === 1 && newCone.length === 1 && newKali.length === 0) {
                atomList.push(["C3", newCone[0], 1]); // n* 
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }
            if (metric === 1 && newCone.length === 0 && newKali.length === 2) {
                const k1 = newKali[0];
                const k2 = newKali[1];
                if (k1 < 0 || k2 < 0) {
                    const step = k1 < 0 ? k1 : k2;
                    const n = k1 > 0 ? k1 : k2;
                    atomList.push(["S3", n, step, 2]); // *22n, 2*n
                } else {
                    stepEdgeCount++;
                    stepEdges.push(9); params.push([defLen]);
                    atomList.push(["S3", k1, -stepEdgeCount, 2]); // *nn
                    atomList.push(["S3", k2, -stepEdgeCount, 2]);
                }
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch };
            }

            // Step 7: Cone & Kali mixing (P-Cases)
            if (newCone.length === 1 && newKali.length === 1) {
                if (isRect) {
                    let atom = ["R4C", newCone[0], newKali[0]];
                    if (isFrieze) {
                        stepEdgeCount++; stepEdges.push(11); params.push([1.0]); atom.push(-stepEdgeCount);
                        stepEdgeCount++; stepEdges.push(12); params.push([1.0]); atom.push(-stepEdgeCount);
                    }
                    atomList.push(atom);
                } else atomList.push([this.findPCase(newCone[0], newKali[0]), newCone[0], newKali[0]]);
            } else {
                for (let i = 0; i < newCone.length; i++) {
                    if (i === newCone.length - 1 && newKali.length === 1) {
                        if (isRect) {
                            let atom = ["R4C", newCone[i], newKali[0]];
                            if (isFrieze) {
                                stepEdgeCount++; stepEdges.push(11); params.push([1.0]); atom.push(-stepEdgeCount);
                                stepEdgeCount++; stepEdges.push(12); params.push([1.0]); atom.push(-stepEdgeCount);
                            }
                            atomList.push(atom);
                        } else atomList.push([this.findPCase(newCone[i], newKali[0]), newCone[i], newKali[0]]);
                    } else {
                        stepEdgeCount++;
                        let joinId = -stepEdgeCount;
                        stepEdges.push(7); 
                        params.push([defLen]);
                        if (isRect) {
                            let atom = ["R4C", newCone[i], joinId];
                            if (isFrieze) {
                                stepEdgeCount++; stepEdges.push(11); params.push([1.0]); atom.push(-stepEdgeCount);
                                stepEdgeCount++; stepEdges.push(12); params.push([1.0]); atom.push(-stepEdgeCount);
                            }
                            atomList.push(atom);
                        } else atomList.push([this.findPCase(newCone[i], joinId), newCone[i], joinId]);
                        newKali.push(joinId);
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
                    stepEdges.push(9); 
                    params.push([defLen]);
                }
                if (newKali.length === 3) {
                    let sheet = this.rotList([newKali[0], newKali[1], newKali[2]]);
                    atomList.push(["S" + (3 + sheet[3]), sheet[0], sheet[1], sheet[2]]);
                }
            }
            return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
        } else {
            // No kaleidoscopes: Decompose cones into Pillows (P)
            newCone.sort((a, b) => b - a);
            
            // Step 5: Consolidate pairs of "2" cones into half-turns
            for (let i = 0; i < newCone.length - 1; i++) {
                if (newCone[i] === 2 && newCone[i + 1] === 2) {
                    stepEdgeCount++;
                    newCone.splice(i, 2, -stepEdgeCount);
                    stepEdges.push(5); 
                    params.push([defLen]);
                    i--;
                }
            }

            // Rotate so negative elements (step edges) come first
            newCone.sort((a, b) => b - a);
            for (let i = 0; i < newCone.length; i++) {
                if (newCone[i] < 0) {
                    const firstPart = newCone.slice(i);
                    const secondPart = newCone.slice(0, i);
                    newCone = [...firstPart, ...secondPart];
                    break;
                }
            }

            const firstInnerMatch = stepEdgeCount;
            
            const isRect = isFrieze || (metric === 0 && newCone.every(x => x < 0 || x === 2));

            if (isRosette && newCone.length === 1) {
                stepEdgeCount++;
                stepEdges.push(10); params.push([0.8]);
                atomList.push(["R3_n", newCone[0], -stepEdgeCount]); // n. Rosette
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }
            if (isRect && newCone.length === 2) {
                let atom = ["R4", newCone[0], newCone[1]];
                if (isFrieze) {
                    stepEdgeCount++; stepEdges.push(11); params.push([1.0]); atom.push(-stepEdgeCount);
                    stepEdgeCount++; stepEdges.push(12); params.push([1.0]); atom.push(-stepEdgeCount);
                }
                atomList.push(atom);
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }
            if (metric === 1 && newCone.length === 2) {
                const c1 = newCone[0];
                const c2 = newCone[1];
                if (c1 < 0 || c2 < 0) {
                    const step = c1 < 0 ? c1 : c2;
                    const n = c1 > 0 ? c1 : c2;
                    atomList.push(["S3", n / 2, step, 2]); // nx, n22
                } else {
                    stepEdgeCount++;
                    stepEdges.push(8); 
                    params.push([defLen, 0]);
                    atomList.push(["S3", c1 / 2, -stepEdgeCount, 2]); // nn
                    atomList.push(["S3", c2 / 2, -stepEdgeCount, 2]);
                }
                return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
            }

            if (newCone.length === 3) {
                let pillow = this.rotList([newCone[0], newCone[1], newCone[2]]);
                atomList.push(["P" + (6 + pillow[3]), pillow[0], pillow[1], pillow[2]]);
            } else {
                while (newCone.length > 3) {
                    stepEdgeCount++;
                    let pillow = this.rotList([newCone[0], newCone[1], -stepEdgeCount]);
                    atomList.push(["P" + (6 + pillow[3]), pillow[0], pillow[1], pillow[2]]);
                    newCone.splice(0, 2, -stepEdgeCount);
                    stepEdges.push(8); 
                    params.push([defLen, 0]);
                }
                if (newCone.length === 3) {
                    let pillow = this.rotList([newCone[0], newCone[1], newCone[2]]);
                    atomList.push(["P" + (6 + pillow[3]), pillow[0], pillow[1], pillow[2]]);
                }
            }
            return { atomList: atomList.reverse(), stepEdges, params, firstInnerMatch, isFrieze };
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
                if (atom[j] === undefined) pList.push(undefined);
                else pList.push(atom[j] > 0 ? atom[j] : struct.params[-atom[j]][0]);
            }
            let shape = this.getAtom(type, pList, metric);
            if (i > 0) {
                const j = mData.glueMatch[i];
                const anchor = mData.match[j][0][0] === i ? mData.match[j][1] : mData.match[j][0];
                const current = mData.match[j][0][0] === i ? mData.match[j][0] : mData.match[j][1];
                
                const nVerts = shape.length;
                const nAnchorVerts = atomPtList[anchor[0]].length;

                const currentP1 = shape[current[1]];
                const currentP2 = shape[(current[1] + 1) % nVerts];
                const anchorP1 = atomPtList[anchor[0]][(anchor[1] + 1) % nAnchorVerts];
                const anchorP2 = atomPtList[anchor[0]][anchor[1]];

                if (metric === 0) {
                    const lenC = this.geomDist(currentP1, currentP2, 0);
                    const lenA = this.geomDist(anchorP1, anchorP2, 0);
                    if (lenC > 1e-6) {
                        const scale = lenA / lenC;
                        shape = shape.map(v => [1, currentP1[1] + (v[1] - currentP1[1]) * scale, currentP1[2] + (v[2] - currentP1[2]) * scale]);
                    }
                }

                const mat = this.isomSeg2Seg(
                    shape[current[1]], shape[(current[1] + 1) % nVerts],
                    anchorP1, anchorP2,
                    struct.params[j][1] || 0, metric
                );
                shape = shape.map(v => GeometryMath.multMatVect(mat, v));
            }
            atomPtList.push(shape);
        });

        return atomPtList;
    }

    static buildParamPtList(struct, atoms, mData, metric) {
        const paramPtList = [null];
        for (let j = 1; j < mData.match.length; j++) {
            if (!mData.match[j] || mData.match[j].length === 0) {
                paramPtList.push(null);
                continue;
            }
            let entry = mData.match[j].length === 1 ? mData.match[j][0] : (mData.match[j][0][0] <= mData.match[j][1][0] ? mData.match[j][0] : mData.match[j][1]);
            let atomIdx = entry[0];
            let startVert = entry[1];
            let nVerts = atoms[atomIdx].length;
            let P = atoms[atomIdx][startVert];
            let Q = atoms[atomIdx][(startVert + 1) % nVerts];
            let twist = struct.params[j][1] ?? 0;
            paramPtList.push([P, Q, twist]);
        }
        return paramPtList;
    }

    static getAtom(type, p, metric) {
        if (type.startsWith("R4")) return this.getRectangle(type, p, metric);
        if (type.startsWith("R3")) return this.getRosette(type, p, metric);
        if (type.startsWith("T3")) return this.getTriangle(type, p, metric);
        if (type[0] === "S") return this.getSheet(type, p, metric);
        if (type[0] === "C") return this.getPCase(type, p, metric);
        if (type[0] === "P") return this.getPillow(type, p, metric); 
        return this.solve3Ang(Math.PI / 2, Math.PI / 2, Math.PI / 2, metric);
    }

    static getRectangle(type, p, metric) {
        let w = (p[2] !== undefined) ? p[2] / 2 : ((p[0] !== undefined && p[0] !== INF) ? p[0] / 2 : 0.5);
        let h = (p[3] !== undefined) ? p[3] / 2 : ((p[1] !== undefined && p[1] !== INF) ? p[1] / 2 : 0.5);
        return [[1, -w, h], [1, w, h], [1, w, -h], [1, -w, -h]];
    }

    static getRosette(type, p, metric) {
        const n = p[0] === INF ? 999999 : p[0];
        const A = (type === "R3_n") ? (2 * Math.PI / n) : (Math.PI / n);
        const R = (p[1] !== undefined) ? p[1] : 0.8;
        return [
            [1, R * Math.cos(A), R * Math.sin(A)], // V0: Outer Crust
            [1, R, 0],                             // V1: Right Radius
            [1, 0, 0]                      // V2: Cone Origin
        ];
    }

    static getTriangle(type, p, metric) {
        let n = p[0];
        if (type === "T3_k") return this.solve3Ang(Math.PI / n, Math.PI / 2, Math.PI / 2, metric);
        return this.solve3Ang(2 * Math.PI / n, Math.PI / 2, Math.PI / 2, metric);
    }

    static getSheet(type, p, metric) {
        if (type === "S6") return this.solve0Ang(p[0], p[1], p[2], metric);
        if (type === "S5") return this.solve1Ang(p[0], p[1], Math.PI/p[2], metric);
        if (type === "S4") return this.solve2Ang(p[0], Math.PI/p[1], Math.PI/p[2], metric);
        return this.solve3Ang(Math.PI/p[0], Math.PI/p[1], Math.PI/p[2], metric);
    }

    static getPCase(type, p, metric) {
        if (type === "C3") {
            if (metric === 1 && p[0] === 2) {
                return this.solve3Ang(Math.PI/p[1], Math.PI/2, Math.PI/2, metric); // Fix for 2*n degenerate triangle
            }
            return this.solve3Ang(2*Math.PI/p[0], Math.PI/p[1]/2, Math.PI/p[1]/2, metric);
        }
        if (type === "C4") return this.solve2Ang(p[0], Math.PI/p[1]/2, Math.PI/p[1]/2, metric);
        if (type === "C5") {
            const a = 2*Math.PI/p[0], s1 = p[1], s2 = Math.asinh(Math.sqrt((1+Math.cos(a))/(Math.cosh(s1)-1)));
            return this.solve1Ang(s2, s2, a, metric);
        }
        const s1 = p[0], s3 = p[1], s2 = Math.asinh(Math.sqrt((Math.cosh(s1)+1)/(Math.cosh(s3)-1)));
        return this.solve0Ang(s2, s2, s1, metric);
    }

    static getPillow(type, p, metric) {
        let s1, s2, m, mid1, mid2, vert1, vert2, myMat;

        if (type === "P6") {
            const a1 = Math.PI / p[0], a2 = Math.PI / p[1], a3 = Math.PI / p[2];
            s1 = this.solve3Ang(a1, a3, a2, metric);
            m = this.isomSeg2SegFlip(s1[0], s1[1], s1[0], s1[1], metric);
            s2 = s1.map(v => GeometryMath.multMatVect(m, v));
            mid1 = this.geomMidPoint(s1[0], s1[2], metric);
            mid2 = this.geomMidPoint(s2[0], s2[2], metric);
            myMat = this.isomSeg2Seg(s1[2], s1[1], s2[2], s2[1], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            return [s2[0], mid2, s2[2], vert1, s2[1], mid1];
        } 
        else if (type === "P7") {
            const l1 = p[0] / 2, a2 = Math.PI / p[1], a3 = Math.PI / p[2];
            s1 = this.solve2Ang(l1, a2, a3, metric);
            m = this.isomSeg2SegFlip(s1[1], s1[2], s1[1], s1[2], metric);
            s2 = s1.map(v => GeometryMath.multMatVect(m, v));
            mid1 = this.geomMidPoint(s1[3], s1[0], metric);
            mid2 = this.geomMidPoint(s2[0], s2[3], metric);
            myMat = this.isomSeg2Seg(s1[2], s1[3], s2[2], s2[3], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            return [s1[0], s2[0], mid2, s2[3], vert1, s1[2], mid1];
        } 
        else if (type === "P8") {
            const l1 = p[0] / 2, l2 = p[1] / 2, a3 = Math.PI / p[2];
            s1 = this.solve1Ang(l1, l2, a3, metric);
            m = this.isomSeg2SegFlip(s1[0], s1[4], s1[0], s1[4], metric);
            s2 = s1.map(v => GeometryMath.multMatVect(m, v));
            mid1 = this.geomMidPoint(s2[1], s2[2], metric);
            mid2 = this.geomMidPoint(s1[1], s1[2], metric);
            myMat = this.isomSeg2Seg(s1[4], s2[3], s1[4], s1[3], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            vert2 = GeometryMath.multMatVect(myMat, s2[2]);
            return [s2[1], s1[1], mid2, s1[2], vert2, vert1, s1[4], mid1];
        } else { // P9
            const l1 = p[0] / 2, l2 = p[1] / 2, l3 = p[2] / 2;
            s1 = this.solve0Ang(l1, l2, l3, metric);
            m = this.isomSeg2SegFlip(s1[1], s1[2], s1[1], s1[2], metric);
            s2 = s1.map(v => GeometryMath.multMatVect(m, v));
            mid1 = this.geomMidPoint(s1[5], s1[0], metric);
            mid2 = this.geomMidPoint(s2[0], s2[5], metric);
            myMat = this.isomSeg2Seg(s1[3], s1[4], s2[3], s2[4], 0, metric);
            vert1 = GeometryMath.multMatVect(myMat, mid1);
            vert2 = GeometryMath.multMatVect(myMat, s1[5]);
            const myLine = this.points2Line(s2[3], s1[3], metric);
            const foot1 = this.geomFootOfPerp(vert1, myLine, metric);
            const foot2 = this.geomFootOfPerp(mid1, myLine, metric);
            return [s1[0], s2[0], mid2, s2[5], vert2, vert1, foot1, foot2, mid1];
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
                sideAT = -0.5; // Scale factor for Euclidean (Arbitrary size)
        }
        const sideA = [sideAT, sideAX, -sideAY];
        const res = [
            this.intersect(sideB, sideC, metric),
            this.intersect(sideC, sideA, metric),
            this.intersect(sideA, sideB, metric)
        ];
        if (metric === 1) {
            // Fix for Spherical Equator ambiguity: Ensure V1 and V2 don't wrap the long way around
            if (Math.abs(res[1][0]) < 1e-5 && Math.abs(res[2][0]) < 1e-5) {
                if (res[1][1] * res[2][1] + res[1][2] * res[2][2] < 0) {
                    res[2] = [-res[2][0], -res[2][1], -res[2][2]];
                }
            }
        }
        return res;
    }

    static solve2Ang(alpha, beta, gamma, metric) {
        if (metric === 0) {
            const l = alpha, a = Math.abs(beta), b = Math.abs(gamma), h = 0.5; 
            return [[1, l + h / Math.tan(b), h], [1, -h / Math.tan(a), h], [1, 0, 0], [1, l, 0]];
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
            const l1 = alpha, l2 = Math.abs(beta), h = 0.5;
            return [[1, l1, l2 + h], [1, -0.5, l2 + h], [1, 0, l2], [1, 0, 0], [1, l1, 0]];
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
            return [[1, l1, l2 + 0.5], [1, -0.5, l2 + 0.5], [1, 0, l2], [1, 0, 0], [1, l1, 0], [1, l1 + 0.5, l2 / 2]];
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
        if (type.startsWith("R4")) {
            if (idx === 1) return 0;
            if (idx === 2) return 1;
            if (idx === 3) return 0; // Frieze Width (Top Edge)
            if (idx === 4) return 1; // Frieze Height (Right Edge)
        }
        if (type.startsWith("R3")) return 1; // Rosette Radius (Radial Edge)
        
        if (type.startsWith("S")) return (type === "S3") ? idx - 1 : 2 * idx - 2;
        if (type.startsWith("C")) {
            if (type === "C3") return idx - 1;
            if (type === "C4") return 1;
            return 7 - 3 * idx;
        }
        if (type.startsWith("P")) return 3 * (idx - 1);
        return 0;
    }

    static atomEdge(atom, vertNum, struct) {
        const type = atom[0];
        
        if (type === "R3_n") {
            if (vertNum === 0) return -1; // Crust = unglued limit
            if (vertNum === 1) return [2, true]; // Rads rotate
            if (vertNum === 2) return [1, true];
            return -1;
        }
        if (type === "R3_star") {
            if (vertNum === 0) return -1; // Crust = unglued limit
            if (vertNum === 1) return [1, false]; // Rads mirror
            if (vertNum === 2) return [2, false];
            return -1;
        }

        // Dynamic Frieze Strip & Finite Rectangle Engine
        if (type.startsWith("R4")) {
            let s1 = atom[1] < 0 ? struct.stepEdges[-atom[1]] : (atom[1] === 2 ? 5 : 0);
            let s2 = atom[2] < 0 ? struct.stepEdges[-atom[2]] : (atom[2] === 2 ? 5 : 0);

            // 1. FRIEZE PATTERNS
            if (struct.isFrieze) {
                if (vertNum === 0) return [-1, -1]; // Top is explicitly unglued
                
                if (type === "R4") {
                    if (vertNum === 2) return [-1, -1]; // No horizontal mirrors
                    
                    if (atom[1] < 0 && s1 === 2) return (vertNum === 1) ? [3, 2] : [1, 2]; // Step
                    if (atom[2] < 0 && s2 === 2) return (vertNum === 1) ? [3, 2] : [1, 2]; // Step
                    if (atom[1] < 0 && s1 === 5) return [vertNum, 3]; // Spinning Hop (half-turns)
                    if (atom[2] < 0 && s2 === 5) return [vertNum, 3]; // Spinning Hop
                    
                    return (vertNum === 1) ? [3, 1] : [1, 1]; // Hop (Translations)
                }
                
                if (type === "R4X") {
                    // Jump (∞*)
                    if (vertNum === 2) return [2, 0]; // Horizontal Mirror
                    return (vertNum === 1) ? [3, 1] : [1, 1]; // Translations
                }
                
                if (type === "R4K") {
                    // Sidle (*∞∞), Spinning Sidle (2*∞), Spinning Jump (*22∞)
                    if (vertNum === 2) {
                        if (s1 === 4 || s2 === 4) return [2, 3]; // Spinning Sidle (Fold on bottom)
                        if (s1 === 6 || s2 === 6) return [2, 0]; // Spinning Jump (Mirror on bottom)
                        return [-1, -1]; // Sidle (*∞∞) has no bottom mirror
                    }
                    // Left and Right are always vertical mirrors for R4K
                    return [vertNum, 0];
                }
                
                // Fallback for native/uncaught configurations (e.g. single mirrors)
                return [-1, -1];
            }

            // 2. EXPLICIT 2D EUCLIDEAN RECTANGLES
            
            // Torus "o": Handles
            if (type === "R4" && s1 === 3 && s2 === 3) {
                if (vertNum === 0) return [2, 1];
                if (vertNum === 2) return [0, 1];
                if (vertNum === 1) return [3, 1];
                if (vertNum === 3) return [1, 1];
            }
            // Klein "xx": Crosscaps
            if (type === "R4" && s1 === 2 && s2 === 2) {
                if (vertNum === 0) return [0, 4]; // Crosscap
                if (vertNum === 2) return [2, 4]; // Crosscap
                if (vertNum === 1) return [3, 1];
                if (vertNum === 3) return [1, 1];
            }
            // "22x": Half-turns & Crosscap
            if (type === "R4" && ((s1 === 5 && s2 === 2) || (s1 === 2 && s2 === 5))) {
                if (vertNum === 0) return [0, 3]; // Half-turn
                if (vertNum === 2) return [2, 4]; // Crosscap glide
                if (vertNum === 1) return [3, 1];
                if (vertNum === 3) return [1, 1];
            }
            // "2222": Half-turns
            if (type === "R4" && s1 === 5 && s2 === 5) {
                if (vertNum === 0) return [0, 3];
                if (vertNum === 2) return [2, 3];
                if (vertNum === 1) return [3, 1];
                if (vertNum === 3) return [1, 1];
            }
            // "**" (pm): Mirrors
            if (type === "R4K" && s1 === 1 && s2 === 1) {
                if (vertNum === 0) return [2, 1];
                if (vertNum === 2) return [0, 1];
                if (vertNum === 1) return [1, 0];
                if (vertNum === 3) return [3, 0];
            }
            // "*x" (cm): Glide & Mirror
            if (type === "R4X") {
                if (vertNum === 0) return [0, 0]; // Mirror
                if (vertNum === 2) return [2, 4]; // Glide (Crosscap)
                if (vertNum === 1) return [3, 1]; // Translate
                if (vertNum === 3) return [1, 1];
            }
            // "22*" (pmg): Half-turns & Mirror
            if (type === "R4K" && s1 === 4 && s2 === 4) {
                if (vertNum === 0) return [0, 3];
                if (vertNum === 1) return [1, 0];
                if (vertNum === 2) return [2, 3];
                if (vertNum === 3) return [3, 0];
            }
            // "*2222" (pmm): Mirrors
            if (type === "R4K" && s1 === 6 && s2 === 6) {
                if (vertNum === 0) return [0, 0];
                if (vertNum === 2) return [2, 0];
                if (vertNum === 1) return [1, 0];
                if (vertNum === 3) return [3, 0];
            }
            // "2*22" (cmm): Centro-symmetric half-turn & 3 Mirrors
            if (type === "R4K" && ((s1 === 6 && s2 === 4) || (s1 === 4 && s2 === 6))) {
                if (vertNum === 0) return [0, 0]; // Mirror
                if (vertNum === 1) return [1, 0]; // Mirror
                if (vertNum === 2) return [2, 3]; // Centro-symmetric (Half-turn)
                if (vertNum === 3) return [3, 0]; // Mirror
            }

            // Fallback for native/uncaught configurations (e.g. single mirrors)
            let pVal = atom[(vertNum === 1) ? 1 : 2];
            if (pVal < 0) return -1; // Native Step Edge (Crosscaps, Folds)
            if (pVal === 2) return [vertNum, 3];
            
            if (type === "R4K") return [vertNum, 0];
            if (type === "R4C") return (vertNum === 1) ? [vertNum, 3] : [vertNum, 0];
            
            return (vertNum === 1) ? [3, 1] : [1, 1];
        }

        // Generic logic checking if standard parameters generated a step edge natively!
        if (type === "S3") {
            if (atom[vertNum + 1] < 0) return -1; // Safely triggers generator lookup!
            
            let isCone = false;
            for (let i = 1; i <= 3; i++) {
                if (atom[i] < 0) {
                    const stepType = struct.stepEdges[-atom[i]];
                    // Crosscaps (2), Half-turns (5), Cone-Cone (8) map legs directly to each other!
                    if (stepType === 2 || stepType === 5 || stepType === 8) isCone = true;
                }
            }

            if (isCone) {
                if (vertNum === 0) return [2, true];
                if (vertNum === 2) return [0, true];
                return [vertNum, false];
            } else {
                return [vertNum, false]; // Default: All Mirrors
            }
        }

        switch (type) {
            case "S4": if (vertNum === 0) return -1; return [vertNum, false];
            case "S5": if (vertNum === 0 || vertNum === 2) return -1; return [vertNum, false];
            case "S6": if (vertNum === 0 || vertNum === 2 || vertNum === 4) return -1; return [vertNum, false];
            case "C3":
                if (atom[vertNum + 1] < 0) return -1;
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
            let result = this.atomEdge(struct.atomList[atomIdx], vertIdx, struct);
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
            } else if (Array.isArray(result) && result[0] === -1 && result[1] === -1) {
                genMaps.push([-1, -1]);
            } else {
                let [mappedVert, isDirect] = result;
                let orient = isDirect === true ? 1 : (isDirect === false ? 0 : isDirect);
                genMaps.push([lookup.get(atomIdx + "," + mappedVert), orient]);
            }
        }
        return { borderFD, genMaps };
    }

    static buildAllGenMats(modelFD, borderFD, genMaps, struct, metric) {
        const n = modelFD.length, allGenMats = [];
        for (let i = 0; i < n; i++) {
            if (genMaps[i] === null) { allGenMats.push(null); continue; }
            const [j, orient] = genMaps[i];
            if (j === -1) { allGenMats.push(null); continue; } // Unglued boundaries go nowhere

            const Pi = modelFD[i], Qi = modelFD[(i + 1) % n];

            let stepType = 0, twist = 0;
            let [atomIdx, vertIdx] = borderFD[i];
            let [jAtomIdx, jVertIdx] = borderFD[j];

            for (let k = 1; k <= struct.firstInnerMatch; k++) {
                if (!struct.match[k] || struct.match[k].length === 0) continue;
                let found = false;
                for (let side = 0; side < struct.match[k].length; side++) {
                    if (struct.match[k][side][0] === atomIdx && struct.match[k][side][1] === vertIdx) {
                        stepType = struct.stepEdges[k];
                        twist = struct.params[k][1] || 0;
                        found = true; break;
                    } else if (struct.match[k][side][0] === jAtomIdx && struct.match[k][side][1] === jVertIdx) {
                        stepType = struct.stepEdges[k];
                        twist = struct.params[k][1] || 0;
                        found = true; break;
                    }
                }
                if (found) break;
            }

            if (orient === 0) { allGenMats.push(this.reflMat(this.points2Line(Pi, Qi, metric), metric)); continue; }
            if (orient === 1) {
                const Pj = modelFD[j], Qj = modelFD[(j + 1) % n];
                allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qj, Pj, twist, metric)); continue;
            }
            if (orient === 2) {
                const Pj = modelFD[j], Qj = modelFD[(j + 1) % n];
                allGenMats.push(this.isomSeg2SegFlip(Pi, Qi, Pj, Qj, metric)); continue;
            }
            if (orient === 3) {
                allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qi, Pi, 0, metric)); continue;
            }
            if (orient === 4) {
                let mid1 = this.geomMidPoint(Pi, Qi, metric);
                allGenMats.push(this.isomSeg2SegFlip(Pi, mid1, mid1, Qi, metric));
                allGenMats.push(this.isomSeg2SegFlip(Qi, mid1, mid1, Pi, metric)); 
                continue; // Crosscap (2 generators!)
            }

            if (orient === -1) {
                if (j !== i) {
                    const Pj = modelFD[j], Qj = modelFD[(j + 1) % n];
                    allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qj, Pj, twist, metric));
                } else {
                    switch (stepType) {
                        case 4: case 5: allGenMats.push(this.isomSeg2Seg(Pi, Qi, Qi, Pi, 0, metric)); break;
                        case 6: case 7: allGenMats.push(this.reflMat(this.points2Line(Pi, Qi, metric), metric)); break;
                        case 2: {
                            let mid1 = this.geomMidPoint(Pi, Qi, metric);
                            allGenMats.push(this.isomSeg2SegFlip(Pi, mid1, mid1, Qi, metric));
                            allGenMats.push(this.isomSeg2SegFlip(Qi, mid1, mid1, Pi, metric)); break;
                        }
                        default: allGenMats.push(null);
                    }
                }
                continue;
            }

            allGenMats.push(null);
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
            return this.reflMat(this.euclideanBisector(P, Q), 0);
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

    static inverse(M) {
        const det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                  - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                  + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
        if (Math.abs(det) < 1e-10) return [[1,0,0],[0,1,0],[0,0,1]];
        const invDet = 1 / det;
        return [
            [
                (M[1][1] * M[2][2] - M[1][2] * M[2][1]) * invDet,
                (M[0][2] * M[2][1] - M[0][1] * M[2][2]) * invDet,
                (M[0][1] * M[1][2] - M[0][2] * M[1][1]) * invDet
            ],
            [
                (M[1][2] * M[2][0] - M[1][0] * M[2][2]) * invDet,
                (M[0][0] * M[2][2] - M[0][2] * M[2][0]) * invDet,
                (M[0][2] * M[1][0] - M[0][0] * M[1][2]) * invDet
            ],
            [
                (M[1][0] * M[2][1] - M[1][1] * M[2][0]) * invDet,
                (M[0][1] * M[2][0] - M[0][0] * M[2][1]) * invDet,
                (M[0][0] * M[1][1] - M[0][1] * M[1][0]) * invDet
            ]
        ];
    }

    static points2Line(P, Q, metric) {
        const res = GeometryMath.cross(P, Q);
        if (metric === 0) {
            const d = Math.hypot(P[1] - Q[1], P[2] - Q[2]);
            return [res[0] / d, res[1] / d, res[2] / d];
        }
        const d = this.geomDist(P, Q, metric);
        const sd = this.s(d, metric);
        return [metric === -1 ? -res[0] / sd : res[0] / sd, res[1] / sd, res[2] / sd];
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

    static deduplicateGenerators(allGenMats, testPt, metric) {
        const uniqGens = [];
        const mappedCents = allGenMats.map(mat => {
            if (!mat) return null;
            const cent = GeometryMath.multMatVect(mat, testPt);
            return this.geomDist(cent, testPt, metric) < 1e-4 ? null : cent;
        });
        
        for (let i = 0; i < mappedCents.length; i++) {
            if (!mappedCents[i]) continue;
            let isUnique = true;
            for (let k = 0; k < uniqGens.length; k++) {
                if (this.geomDist(mappedCents[i], mappedCents[uniqGens[k]], metric) < 1e-4) {
                    isUnique = false; break;
                }
            }
            if (isUnique) uniqGens.push(i);
        }
        return uniqGens.map(i => allGenMats[i]);
    }

    static buildYardMats(modelFD, genMats, metric) {
        const identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        const yardMats = [identity];
        if (!genMats || genMats.length === 0) return yardMats;
        
        for (let k = 0; k < genMats.length; k++) {
            if (genMats[k]) yardMats.push(genMats[k]);
        }
        
        return yardMats;
    }

    static buildTownMats(modelFD, genMats, testPt, metric) {
        const identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        if (!genMats || genMats.length === 0) return [identity];
        
        const townMats = [];
        const queue = [identity];
        const visitedCenters = [];
        
        const tMax = 15.0; // Hyperbolic threshold cutoff
        const dMax = 12.0; // Euclidean threshold radius
        const maxTiles = 800; // Hard JS rendering limit
        
        let head = 0;
        while (head < queue.length && townMats.length < maxTiles) {
            const currentMat = queue[head++];
            const center = GeometryMath.multMatVect(currentMat, testPt);
            
            if (metric === -1 && center[0] > tMax) continue;
            if (metric === 0 && (center[1]*center[1] + center[2]*center[2]) > dMax*dMax) continue;
            
            let isDup = false;
            for (let i = 0; i < visitedCenters.length; i++) {
                if (this.geomDist(center, visitedCenters[i], metric) < 1e-4) {
                    isDup = true; break;
                }
            }
            if (isDup) continue;
            
            visitedCenters.push(center);
            townMats.push(currentMat);
            
            for (let k = 0; k < genMats.length; k++) {
                if (genMats[k]) queue.push(this.multMatMat(currentMat, genMats[k]));
            }
        }
        return townMats;
    }

    static transOrigMat(P, metric) {
        if (metric === 0) return [[1, 0, 0], [P[1], 1, 0], [P[2], 0, 1]];
        if (P[0] < -1 + EPSILON) {
            return [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]; // Guard against 180-degree singularity
        }
        return [
            [P[0], -metric*P[1], -metric*P[2]],
            [P[1], -metric*P[1]*P[1]/(P[0]+1)+1, -metric*P[1]*P[2]/(P[0]+1)],
            [P[2], -metric*P[1]*P[2]/(P[0]+1),   -metric*P[2]*P[2]/(P[0]+1)+1]
        ];
    }

    static transMat(P, Q, metric) {
        if (metric === 0) {
            return [
                [1, 0, 0],
                [Q[1] - P[1], 1, 0],
                [Q[2] - P[2], 0, 1]
            ];
        }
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
        
        let A;
        if (metric === 0) {
            let sx = 0, sy = 0;
            for (let i = 0; i < n; i++) { sx += modelFD[i][1]; sy += modelFD[i][2]; }
            A = [1, sx / n, sy / n];
        } else {
            let sum = [0, 0, 0];
            for (let i = 0; i < n; i++) sum = this.vectPlus(sum, modelFD[i]);
            let d = (metric * sum[0] * sum[0]) + sum[1] * sum[1] + sum[2] * sum[2];
            if (Math.abs(d) < EPSILON) A = modelFD[0];
            else {
                let s = 1 / Math.sqrt(Math.abs(d));
                if (metric === -1 && sum[0] < 0) s = -s;
                A = [sum[0] * s, sum[1] * s, sum[2] * s];
            }
        }

        let totalArea = 0, cx = 0, cy = 0, cz = 0;
        for (let i = 0; i < n; i++) {
            let B = modelFD[i], C = modelFD[(i + 1) % n];
            let area = this.geomTriangleArea(A, B, C, metric);
            if (!isFinite(area) || area < EPSILON) continue;
            
            let triCent;
            if (metric === 0) {
                triCent = [1, (A[1]+B[1]+C[1])/3, (A[2]+B[2]+C[2])/3];
            } else {
                let sum3 = this.vectPlus(this.vectPlus(A, B), C);
                let d3 = (metric * sum3[0] * sum3[0]) + sum3[1] * sum3[1] + sum3[2] * sum3[2];
                let s3 = 1 / Math.sqrt(Math.abs(d3));
                if (metric === -1 && sum3[0] < 0) s3 = -s3;
                triCent = [sum3[0] * s3, sum3[1] * s3, sum3[2] * s3];
            }
            
            cx += area * triCent[0]; cy += area * triCent[1]; cz += area * triCent[2];
            totalArea += area;
        }
        
        if (totalArea < EPSILON) return A;
        
        if (metric === 0) {
            return [1, cy / totalArea, cz / totalArea];
        } else {
            let dF = (metric * cx * cx) + cy * cy + cz * cz;
            let sF = 1 / Math.sqrt(Math.abs(dF));
            if (metric === -1 && cx < 0) sF = -sF;
            return [cx * sF, cy * sF, cz * sF];
        }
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