export class TopologyBuilder {
    constructor() {
        this.reset();
    }

    reset() {
        this.atomList = [];
        this.stepEdges = [0];
        this.params = [0];
        this.match = [];
        this.glueMatch = [];
        this.borderFD = [];
        this.genMaps = [];
        this.firstInnerMatch = 0;
    }

    /**
     * Builds the topological structure and parameters for the FD.
     * @param {Object} parsedOrbifold - The object returned by OrbifoldParser.parse()
     */
    build(parsedOrbifold) {
        this.reset();

        this.orbi2Atoms(
            parsedOrbifold.handle, 
            parsedOrbifold.crosscap, 
            parsedOrbifold.cones, 
            parsedOrbifold.kalis
        );

        this.atomList.reverse(); // Start building geometry from the atom with the most connections
        this.buildMatch();
        this.buildBorderFD();

        return {
            atomList: this.atomList,
            stepEdges: this.stepEdges,
            params: this.params, // Format: [length, twist] or [length]
            match: this.match,
            glueMatch: this.glueMatch,
            borderFD: this.borderFD,
            genMaps: this.genMaps,
            firstInnerMatch: this.firstInnerMatch
        };
    }

    orbi2Atoms(handle, crosscap, cone, kali) {
        let stepEdgeCount = 0;
        let newCone = [...cone];
        let newKali = [];
        let newSheet, newPillow;

        for (let i = 0; i < handle; i++) { // step 3: remove handle
            stepEdgeCount++;
            newCone.push(-stepEdgeCount, -stepEdgeCount);
            this.stepEdges.push(3);
            this.params.push([2, 0]); // length 2, twist 0
        }

        for (let i = 0; i < crosscap; i++) { // step 2: remove crosscap
            stepEdgeCount++;
            newCone.push(-stepEdgeCount);
            this.stepEdges.push(2);
            this.params.push([2]); // length 2
        }

        if (kali && kali.length > 0) {
            let myKalis = JSON.parse(JSON.stringify(kali));
            for (let i = 0; i < myKalis.length; i++) {
                if (myKalis[i].length > 1) {
                    for (let j = 0; j < myKalis[i].length - 1; j++) {
                        if (myKalis[i][j] !== 2) {
                            myKalis[i] = myKalis[i].slice(j).concat(myKalis[i].slice(0, j));
                            break;
                        }
                    }
                }
            }

            newKali = [...myKalis[0]];
            if (myKalis.length > 1) { // step 1: join kalis
                let minStepEdgeCount = stepEdgeCount;
                newKali = [...myKalis[0]];
                for (let i = 1; i < myKalis.length; i++) {
                    stepEdgeCount++;
                    newKali.push(-stepEdgeCount);
                    this.stepEdges.push(1);
                    this.params.push([2]);
                    newKali.push(...myKalis[i]);
                }
                for (let i = stepEdgeCount; i > minStepEdgeCount; i--) {
                    newKali.push(-i);
                }
            }

            for (let i = 0; i < newCone.length; i++) { // step 4: "2" cone and kali
                if (newCone[i] === 2) {
                    newCone.splice(i, 1);
                    stepEdgeCount++;
                    newKali.push(-stepEdgeCount);
                    this.stepEdges.push(4);
                    this.params.push([2]); // Bugfix: Only add the param if step 4 is actually created
                    i--;
                }
            }

            for (let i = 0; i < newKali.length - 1; i++) { // step 6: "22" corners adjacent
                if ((newKali[i] === 2) && (newKali[i + 1] === 2)) {
                    stepEdgeCount++;
                    newKali.splice(i, 2, -stepEdgeCount);
                    this.stepEdges.push(6);
                    this.params.push([2]);
                }
            }

            this.firstInnerMatch = stepEdgeCount;
            let pCaseName;
            if ((newCone.length === 1) && (newKali.length === 1)) {
                pCaseName = this.findPCase(newCone[0], newKali[0]);
                this.atomList.push([pCaseName, newCone[0], newKali[0]]);
            } else {
                for (let i = 0; i < newCone.length; i++) {
                    if ((i === newCone.length - 1) && (newKali.length === 1)) {
                        pCaseName = this.findPCase(newCone[i], newKali[0]);
                        this.atomList.push([pCaseName, newCone[i], newKali[0]]);
                    } else {
                        stepEdgeCount++;
                        pCaseName = this.findPCase(newCone[i], -stepEdgeCount);
                        this.atomList.push([pCaseName, newCone[i], -stepEdgeCount]);
                        newKali.push(-stepEdgeCount);
                        this.stepEdges.push(7);
                        this.params.push([2]);
                    }
                }
            }

            if (newKali.length === 3) { // just one sheet
                newSheet = this.rotList([Number(newKali[0]), Number(newKali[1]), Number(newKali[2])]);
                this.atomList.push(["S" + (3 + newSheet[3]), newSheet[0], newSheet[1], newSheet[2]]);
            } else {
                for (let i = 0; i < newKali.length - 3; i++) { // step 9: sheet
                    stepEdgeCount++;
                    newSheet = this.rotList([Number(newKali[i]), Number(newKali[i + 1]), Number(-stepEdgeCount)]);
                    this.atomList.push(["S" + (3 + newSheet[3]), newSheet[0], newSheet[1], newSheet[2]]);
                    newKali.push(-stepEdgeCount);
                    this.stepEdges.push(9);
                    this.params.push([2]);
                    i++;
                    if (i === newKali.length - 4) { // last sheet
                        newSheet = this.rotList([Number(newKali[i + 1]), Number(newKali[i + 2]), Number(newKali[i + 3])]);
                        this.atomList.push(["S" + (3 + newSheet[3]), newSheet[0], newSheet[1], newSheet[2]]);
                    }
                }
            }
        } else { // no kaleidoscopes
            newCone.sort((a, b) => b - a);
            for (let i = 0; i < newCone.length - 1; i++) { // step 5: two "2" cones
                if ((newCone[i] === 2) && (newCone[i + 1] === 2)) {
                    stepEdgeCount++;
                    newCone.splice(i, 2, -stepEdgeCount);
                    this.stepEdges.push(5);
                    this.params.push([2]);
                }
            }

            newCone.sort((a, b) => b - a);
            for (let i = 0; i < newCone.length; i++) { // rotate so step edges come first
                if (newCone[i] < 0) {
                    let firstPart = newCone.slice(i);
                    let secondPart = newCone.slice(0, i);
                    newCone = [...firstPart, ...secondPart];
                    break;
                }
            }

            this.firstInnerMatch = stepEdgeCount;
            if (newCone.length === 2) { // Euclidean R4 atom parameterized implementation
                this.atomList.push(["R4", newCone[0], newCone[1]]);
            } else if (newCone.length === 3) {
                newPillow = this.rotList([newCone[0], newCone[1], newCone[2]]);
                this.atomList.push(["P" + (3 + newPillow[3]), newPillow[0], newPillow[1], newPillow[2]]);
            } else {
                for (let i = 0; i < newCone.length - 3; i++) { // step 8: pillow with twist
                    stepEdgeCount++;
                    newPillow = this.rotList([newCone[i], newCone[i + 1], -stepEdgeCount]);
                    this.atomList.push(["P" + (3 + newPillow[3]), newPillow[0], newPillow[1], newPillow[2]]);
                    newCone.push(-stepEdgeCount);
                    this.stepEdges.push(8);
                    this.params.push([2, 0]); // length 2, twist 0
                    i++;
                    if (i === newCone.length - 4) {
                        newPillow = this.rotList([newCone[i + 1], newCone[i + 2], newCone[i + 3]]);
                        this.atomList.push(["P" + (3 + newPillow[3]), newPillow[0], newPillow[1], newPillow[2]]);
                    }
                }
            }
        }
    }

    rotList(oldList) {
        let A = oldList[0], B = oldList[1], C = oldList[2];
        let cutPoint = 0;
        if (A < 0) {
            if ((B > 0) && (C < 0)) cutPoint = 2;
        } else {
            if (B < 0) cutPoint = 1;
            else if (C < 0) cutPoint = 2;
        }
        let negCount = 0;
        for (let i = 0; i < 3; i++) if (oldList[i] < 0) negCount++;
        let newList = oldList.slice(cutPoint).concat(oldList.slice(0, cutPoint));
        newList.push(negCount);
        return newList;
    }

    findPCase(A, B) {
        return "C" + (3 + 1 * (A < 0) + 2 * (B < 0));
    }

    findJoinCoords(atomType, myIndex) {
        switch (atomType) {
            case "R4": return 2 * myIndex - 2;
            case "S4": case "S5": case "S6": return 2 * myIndex - 2;
            case "C5": case "C6": return 7 - 3 * myIndex;
            case "P4": case "P5": case "P6": return 3 * (myIndex - 1);
        }
        return -1;
    }

    buildMatch() {
        this.match = [0];
        for (let i = 1; i < this.stepEdges.length; i++) this.match.push([]);
        for (let i = 0; i < this.atomList.length; i++) {
            let nextAtom = this.atomList[i];
            for (let j = 1; j < nextAtom.length; j++) {
                if (nextAtom[j] < 0) {
                    let startVert = this.findJoinCoords(nextAtom[0], j);
                    this.match[-nextAtom[j]].push([i, startVert]);
                }
            }
        }

        this.glueMatch = [0];
        for (let i = 1; i < this.atomList.length; i++) {
            for (let j = this.firstInnerMatch + 1; j < this.match.length; j++) {
                if (this.match[j].length === 2) {
                    let idx0 = this.match[j][0][0];
                    let idx1 = this.match[j][1][0];
                    if ((idx0 === i && idx1 < i) || (idx1 === i && idx0 < i)) {
                        this.glueMatch.push(j);
                        break;
                    }
                }
            }
        }
    }

    nVertsForAtom(type) {
        let n = parseInt(type[1]);
        if (type[0] === "P") return n + 3;
        return n;
    }

    atomEdge(atomType, vertNum) {
        switch (atomType) {
            case "R4":
                if (vertNum === 0) return -1;
                if (vertNum === 1) return [3, true];
                if (vertNum === 2) return -1;
                if (vertNum === 3) return [1, true];
                break;
            case "S3": return [vertNum, false];
            case "S4": return vertNum === 0 ? -1 : [vertNum, false];
            case "S5": return (vertNum === 0 || vertNum === 2) ? -1 : [vertNum, false];
            case "S6": return (vertNum === 0 || vertNum === 2 || vertNum === 4) ? -1 : [vertNum, false];
            case "C3":
                if (vertNum === 0) return [2, true];
                if (vertNum === 1) return [1, false];
                if (vertNum === 2) return [0, true];
                break;
            case "C4":
                if (vertNum === 0) return [2, true];
                if (vertNum === 1) return -1;
                if (vertNum === 2) return [0, true];
                if (vertNum === 3) return [3, false];
                break;
            case "C5": return vertNum === 1 ? -1 : (vertNum === 0 ? [0, false] : (vertNum === 2 ? [2, false] : (vertNum === 3 ? [4, true] : [3, true])));
            case "C6": return (vertNum === 1 || vertNum === 4) ? -1 : (vertNum === 0 ? [0, false] : (vertNum === 2 ? [2, false] : (vertNum === 3 ? [5, true] : [3, true])));
            case "P3": return vertNum === 0 ? [5, true] : (vertNum === 1 ? [2, true] : (vertNum === 2 ? [1, true] : (vertNum === 3 ? [4, true] : (vertNum === 4 ? [3, true] : [0, true]))));
            case "P4": return vertNum === 0 ? -1 : (vertNum === 1 ? [6, true] : (vertNum === 2 ? [3, true] : (vertNum === 3 ? [2, true] : (vertNum === 4 ? [5, true] : (vertNum === 5 ? [4, true] : [1, true])))));
            case "P5": return (vertNum === 0 || vertNum === 3) ? -1 : (vertNum === 1 ? [7, true] : (vertNum === 2 ? [4, true] : (vertNum === 4 ? [2, true] : (vertNum === 5 ? [6, true] : (vertNum === 6 ? [5, true] : [1, true])))));
            case "P6": return (vertNum === 0 || vertNum === 3 || vertNum === 6) ? -1 : (vertNum === 1 ? [8, true] : (vertNum === 2 ? [4, true] : (vertNum === 4 ? [2, true] : (vertNum === 5 ? [7, true] : (vertNum === 7 ? [5, true] : [1, true])))));
        }
        return -1;
    }

    buildBorderFD() {
        let currentAtom = 0, currentVert = 0;
        let pendingPartner = null;
        let twistIndices = new Set(), lookup = new Map();

        for (let iter = 0; iter < 10000; iter++) {
            let nVerts = this.nVertsForAtom(this.atomList[currentAtom][0]);
            let nextVert = (currentVert + 1) % nVerts;
            let foundJoin = false;
            for (let j = this.firstInnerMatch + 1; j < this.match.length; j++) {
                if (this.match[j].length < 2) continue;
                for (let matchIdx = 0; matchIdx <= 1; matchIdx++) {
                    if (this.match[j][matchIdx][0] === currentAtom && this.match[j][matchIdx][1] === currentVert) {
                        let otherIdx = 1 - matchIdx;
                        let otherAtom = this.match[j][otherIdx][0];
                        let otherNVerts = this.nVertsForAtom(this.atomList[otherAtom][0]);
                        if (this.stepEdges[j] === 8) pendingPartner = [currentAtom, currentVert];
                        currentAtom = otherAtom;
                        currentVert = (this.match[j][otherIdx][1] + 1) % otherNVerts;
                        foundJoin = true; break;
                    }
                }
                if (foundJoin) break;
            }
            if (!foundJoin) {
                if (pendingPartner !== null) {
                    twistIndices.add(this.borderFD.length);
                    lookup.set(pendingPartner[0] + "," + pendingPartner[1], this.borderFD.length);
                    this.borderFD.push(pendingPartner);
                    pendingPartner = null;
                }
                lookup.set(currentAtom + "," + currentVert, this.borderFD.length);
                this.borderFD.push([currentAtom, currentVert]);
                currentVert = nextVert;
            }
            if (currentAtom === 0 && currentVert === 0) break;
        }

        for (let i = 0; i < this.borderFD.length; i++) {
            if (twistIndices.has(i)) { this.genMaps.push(null); continue; }
            let [atomIdx, vertIdx] = this.borderFD[i];
            let result = this.atomEdge(this.atomList[atomIdx][0], vertIdx);
            if (result === -1) {
                let found = false;
                for (let j = 1; j <= this.firstInnerMatch && !found; j++) {
                    if (!this.match[j] || this.match[j].length === 0) continue;
                    if (this.match[j].length === 1) {
                        if (this.match[j][0][0] === atomIdx && this.match[j][0][1] === vertIdx) {
                            this.genMaps.push([i, -1]); found = true;
                        }
                    } else {
                        for (let side = 0; side <= 1; side++) {
                            if (this.match[j][side][0] === atomIdx && this.match[j][side][1] === vertIdx) {
                                let other = this.match[j][1 - side];
                                this.genMaps.push([lookup.get(other[0] + "," + other[1]), -1]);
                                found = true; break;
                            }
                        }
                    }
                }
                if (!found) this.genMaps.push([-1, -1]);
            } else {
                let [mappedVert, isDirect] = result;
                this.genMaps.push([lookup.get(atomIdx + "," + mappedVert), isDirect ? 1 : 0]);
            }
        }
    }
}