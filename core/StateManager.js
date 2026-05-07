import { GeometryMath } from '../math/GeometryMath.js';

export class StateManager {
    constructor() {
        // --- The Hierarchy ---
        this.modelOrbifold = null; // The canonical math definition
        this.modelFD = []; // Vertices of the Fundamental Domain [v3, v3, ...]
        this.modelFDFill = []; // Visually extended FD for filling
        this.modelFDSegments = []; // Plotted FD boundaries (without infinity edges)
        this.modelAtoms = []; // List of individual atoms [ [v3, v3, v3], ... ]
        this.homeMat = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; // Model -> Home FD Isometry
        this.modelFDCent = [1, 0, 0]; // Center of Model FD for uniqueness testing
        this.yardMats = []; // Immediate neighbor matrices (Generators * Home)
        this.townMats = []; // All visible tile matrices (BFS Result)

        // --- Parameter Editing ---
        this.paramPts = []; // Endpoints for draggable handles [P, Q, twist]
        this.modelStructure = null; // Raw structure object containing the params array
        
        this.editState = {
            active: false,
            paramNum: -1,
            paramEnd: -1, // -1 = twist, 0 = P, 1 = Q
            dragLine: null,
            dragFixedScene: null,
            dragStartHomeMat: null
        };

        // --- Drawing & Symmetry ---
        this.localRegions = []; // Array of { center, localOrbifold, motifs: [] }
        this.globalMotifs = []; // Drawings not contained in a local symmetry zone
    }

    /**
     * Finds which town FD is nearest to the screen origin and re-assigns it as the new Home FD.
     * Incorporates drift correction using a strict 2-point isometry map.
     */
    updateHome(math, GeneratorFactory) {
        if (!this.townMats || this.townMats.length === 0) return null;

        let bestMat = null;
        let minDist = Infinity;
        let bestIndex = -1;

        const testPt = this.modelFDCent || [1, 0, 0];

        for (let i = 0; i < this.townMats.length; i++) {
            const M = this.townMats[i];
            
            const viewMat = GeometryMath.multMatMat(this.homeMat, M);
            const screenPos = GeometryMath.multMatVect(viewMat, testPt);
            
            let dist;
            if (math.metric === 0) {
                dist = screenPos[1]*screenPos[1] + screenPos[2]*screenPos[2];
            } else if (math.metric === -1) {
                dist = screenPos[0]; // t minimizes at origin
            } else {
                dist = -screenPos[0]; // z maximizes at origin
            }

            if (dist < minDist) {
                minDist = dist;
                bestMat = M;
                bestIndex = i;
            }
        }

        if (bestIndex > 0) {
            const rawNewHome = GeometryMath.multMatMat(this.homeMat, bestMat);
            
            if (this.modelFD && this.modelFD.length >= 2 && GeneratorFactory) {
                const V0 = this.modelFD[0];
                const V1 = this.modelFD[1];
                const H0 = GeometryMath.multMatVect(rawNewHome, V0);
                const H1 = GeometryMath.multMatVect(rawNewHome, V1);
                
                // Check determinant orientation to know if we need a flip mapping
                const det = rawNewHome[0][0]*(rawNewHome[1][1]*rawNewHome[2][2] - rawNewHome[1][2]*rawNewHome[2][1])
                          - rawNewHome[0][1]*(rawNewHome[1][0]*rawNewHome[2][2] - rawNewHome[1][2]*rawNewHome[2][0])
                          + rawNewHome[0][2]*(rawNewHome[1][0]*rawNewHome[2][1] - rawNewHome[1][1]*rawNewHome[2][0]);
                
                if (det < 0) {
                    this.homeMat = GeneratorFactory.isomSeg2SegFlip(V0, V1, H0, H1, math.metric);
                } else {
                    this.homeMat = GeneratorFactory.isomSeg2Seg(V0, V1, H0, H1, 0, math.metric);
                }
            } else {
                this.homeMat = rawNewHome;
            }
            return bestMat; // Return the shift so panning anchor can compensate
        }
        return null;
    }

    /**
     * Finds the index of the town FD closest to the given point in Home space.
     * This acts as the Voronoi cell selection to map clicks back to the Model FD.
     */
    getClosestTownMatIndex(homePt, metric, GeneratorFactory) {
        if (!this.townMats || this.townMats.length === 0) return 0;
        let minDist = Infinity;
        let bestIndex = 0;
        const testPt = this.modelFDCent || [1, 0, 0];
        
        for (let i = 0; i < this.townMats.length; i++) {
            const center = GeometryMath.multMatVect(this.townMats[i], testPt);
            const dist = GeneratorFactory.geomDist(center, homePt, metric);
            if (dist < minDist) {
                minDist = dist;
                bestIndex = i;
            }
        }
        return bestIndex;
    }

    /**
     * Hit test parameter handles using the provided projection function.
     * @param {Array} screenPos - [x, y] of mouse
     * @param {Function} projectFn - Function mapping a 3D point to {u, v} screen coordinates
     * @param {Object} GeneratorFactory - Reference to GeneratorFactory class
     * @param {number} metric - Geometry metric (-1, 0, 1)
     * @param {number} hitRadius - Radius in pixels to consider a hit
     */
    hitTestParams(screenPos, projectFn, GeneratorFactory, metric, hitRadius = 8) {
        if (!this.paramPts || !this.modelStructure || !this.modelStructure.stepEdges) return false;
        const { stepEdges } = this.modelStructure;

        // 1. Hit test twist markers (diamonds)
        for (let j = 1; j < this.paramPts.length; j++) {
            if (!this.paramPts[j]) continue;
            if (stepEdges[j] !== 3 && stepEdges[j] !== 8) continue;
            
            const [P, Q, twist] = this.paramPts[j];
            const t = Math.max(0, Math.min(1, twist));
            
            let twistPt = GeneratorFactory.vectPlus(GeneratorFactory.scalarVect(1 - t, P), GeneratorFactory.scalarVect(t, Q));
            if (metric !== 0) {
                const d = (metric * twistPt[0] * twistPt[0]) + twistPt[1] * twistPt[1] + twistPt[2] * twistPt[2];
                let s = 1 / Math.sqrt(Math.abs(d));
                if (metric === -1 && twistPt[0] < 0) s = -s;
                twistPt = [twistPt[0] * s, twistPt[1] * s, twistPt[2] * s];
            }
            
            const sP = projectFn(GeometryMath.multMatVect(this.homeMat, twistPt));
            if (sP && Math.abs(screenPos[0] - sP.u) < hitRadius && Math.abs(screenPos[1] - sP.v) < hitRadius) {
                this.editState = {
                    active: true, paramNum: j, paramEnd: -1,
                    dragLine: GeneratorFactory.points2Line(P, Q, metric),
                    dragStartHomeMat: this.homeMat.map(r => [...r])
                };
                return true;
            }
        }

        // 2. Hit test endpoints
        for (let j = 0; j < this.paramPts.length; j++) {
            if (!this.paramPts[j]) continue;
            if (j === 0 && metric !== 0) continue; // Global handle is Euclidean-only
            const [P, Q] = this.paramPts[j];
            
            const sP = projectFn(GeometryMath.multMatVect(this.homeMat, P));
            const sQ = projectFn(GeometryMath.multMatVect(this.homeMat, Q));
            
            if (j > 0 && sP && Math.abs(screenPos[0] - sP.u) < hitRadius && Math.abs(screenPos[1] - sP.v) < hitRadius) {
                this.editState = {
                    active: true, paramNum: j, paramEnd: 0,
                    dragFixedScene: Q, dragLine: GeneratorFactory.points2Line(P, Q, metric),
                    dragStartHomeMat: this.homeMat.map(r => [...r])
                };
                return true;
            }
            if (sQ && Math.abs(screenPos[0] - sQ.u) < hitRadius && Math.abs(screenPos[1] - sQ.v) < hitRadius) {
                this.editState = {
                    active: true, paramNum: j, paramEnd: 1,
                    dragFixedScene: P, dragLine: GeneratorFactory.points2Line(P, Q, metric),
                    dragStartHomeMat: this.homeMat.map(r => [...r])
                };
                return true;
            }
        }
        return false;
    }

    /**
     * Update parameter during drag.
     * @param {Array} mouseScene - 3D scene point mapped from screen
     * @param {number} metric - geometry metric (-1, 0, 1)
     * @param {Object} GeneratorFactory - Reference to GeneratorFactory class
     */
    updateParamDrag(mouseScene, metric, GeneratorFactory) {
        if (!this.editState.active) return false;
        
        const { paramNum, paramEnd, dragLine, dragFixedScene } = this.editState;
        
        if (paramNum === 0 && metric === 0) {
            const P = this.paramPts[0][0]; // Center
            const Q = this.paramPts[0][1]; // Vertex 0
            const dx1 = Q[1] - P[1], dy1 = Q[2] - P[2];
            const dx2 = mouseScene[1] - P[1], dy2 = mouseScene[2] - P[2];
            
            const len1 = Math.hypot(dx1, dy1);
            const len2 = Math.hypot(dx2, dy2);
            if (len1 < 1e-5 || len2 < 1e-5) return false;
            
            const scale = len2 / len1;
            const angle = Math.atan2(dy2, dx2) - Math.atan2(dy1, dx1);
            
            const cosA = Math.cos(angle) * scale;
            const sinA = Math.sin(angle) * scale;
            
            const tx = P[1] - P[1]*cosA + P[2]*sinA;
            const ty = P[2] - P[1]*sinA - P[2]*cosA;
            
            const M = [
                [1, 0, 0],
                [tx, cosA, -sinA],
                [ty, sinA, cosA]
            ];
            
            this.homeMat = GeometryMath.multMatMat(this.editState.dragStartHomeMat, M);
            return "redraw";
        }
        
        const F = GeneratorFactory.geomFootOfPerp(mouseScene, dragLine, metric);

        if (paramEnd === -1) {
            // Twist drag
            const [P, Q] = this.paramPts[paramNum];
            const lenPQ = GeneratorFactory.geomDist(P, Q, metric);
            if (lenPQ > 1e-5) {
                const distPF = GeneratorFactory.geomDist(P, F, metric);
                const distFQ = GeneratorFactory.geomDist(F, Q, metric);
                let t = 0;
                if (distPF + distFQ < lenPQ + 0.001) t = distPF / lenPQ;
                else if (distFQ <= lenPQ) t = 1;
                
                this.modelStructure.params[paramNum][1] = t;
                this.paramPts[paramNum][2] = t; // Live update twist for render
                return true; // true means parameter changed
            }
        } else {
            // Length drag
            if (GeneratorFactory.geomDist(F, dragFixedScene, metric) < 1e-4) return false;
            const newLen = GeneratorFactory.geomDist(F, dragFixedScene, metric);
            this.modelStructure.params[paramNum][0] = newLen;
            return true; // true means parameter changed
        }
        return false;
    }

    /**
     * Adds a local symmetry definition.
     * @param {string} type - 'circle', 'ring', 'rect'
     * @param {Object} geometry - {center, radius, etc}
     */
    addLocalRegion(type, geometry, orbifoldRes) {
        this.localRegions.push({
            type, geometry, localOrbifold: orbifoldRes, motifs: []
        });
    }

    static get GALLERY() {
        return {
            "Hyperbolic": [
                { name: "*732", h:0, x:0, c:[], k:[[7,3,2]], icon: "star732" },
                { name: "732", h:0, x:0, c:[7,3,2], k:[], icon: "732" },
                { name: "*832", h:0, x:0, c:[], k:[[8,3,2]], icon: "star832" },
                { name: "832", h:0, x:0, c:[8,3,2], k:[], icon: "832" },
                { name: "3*4", h:0, x:0, c:[3], k:[[4]], icon: "3star4" }
            ],
            "Euclidean": [
                { name: "*632", h:0, x:0, c:[], k:[[6,3,2]], icon: "star632" },
                { name: "632", h:0, x:0, c:[6,3,2], k:[], icon: "632" },
                { name: "*442", h:0, x:0, c:[], k:[[4,4,2]], icon: "star442" },
                { name: "442", h:0, x:0, c:[4,4,2], k:[], icon: "442" },
                { name: "4*2", h:0, x:0, c:[4], k:[[2]], icon: "4star2" },
                { name: "*333", h:0, x:0, c:[], k:[[3,3,3]], icon: "star333" },
                { name: "333", h:0, x:0, c:[3,3,3], k:[], icon: "333" },
                { name: "3*3", h:0, x:0, c:[3], k:[[3]], icon: "3star3" },
                { name: "*2222", h:0, x:0, c:[], k:[[2,2,2,2]], icon: "star2222" },
                { name: "2*22", h:0, x:0, c:[2], k:[[2,2]], icon: "2star22" },
                { name: "22*", h:0, x:0, c:[2,2], k:[[]], icon: "22star" },
                { name: "22x", h:0, x:1, c:[2,2], k:[], icon: "22x" },
                { name: "2222", h:0, x:0, c:[2,2,2,2], k:[], icon: "2222" },
                { name: "**", h:0, x:0, c:[], k:[[],[]], icon: "starstar" },
                { name: "*x", h:0, x:1, c:[], k:[[]], icon: "starx" },
                { name: "xx", h:0, x:2, c:[], k:[], icon: "xx" },
                { name: "o", h:1, x:0, c:[], k:[], icon: "o" }
            ],
            "Frieze": [
                { name: "Hop (∞∞)", h:0, x:0, c:['n', 'n'], k:[], icon: "infinf" },
                { name: "Jump (∞*)", h:0, x:0, c:['n'], k:[[]], icon: "infstar" },
                { name: "Sidle (*∞∞)", h:0, x:0, c:[], k:[['n', 'n']], icon: "starinfinf" },
                { name: "Step (∞x)", h:0, x:1, c:['n'], k:[], icon: "infx" },
                { name: "Spinning Hop (22∞)", h:0, x:0, c:[2, 2, 'n'], k:[], icon: "22inf" },
                { name: "Spinning Sidle (2*∞)", h:0, x:0, c:[2], k:[['n']], icon: "2starinf" },
                { name: "Spinning Jump (*22∞)", h:0, x:0, c:[], k:[[2,2,'n']], icon: "star22inf" }
            ],
            "Rosette": [
                { name: "Cyclic (n.)", h:0, x:0, c:['n'], k:[], icon: "ndot" },
                { name: "Dihedral (*n.)", h:0, x:0, c:[], k:[['n']], icon: "starndot" }
            ],
            "Spherical": [
                { name: "*532", h:0, x:0, c:[], k:[[5,3,2]], icon: "star532" },
                { name: "532", h:0, x:0, c:[5,3,2], k:[], icon: "532" },
                { name: "*432", h:0, x:0, c:[], k:[[4,3,2]], icon: "star432" },
                { name: "432", h:0, x:0, c:[4,3,2], k:[], icon: "432" },
                { name: "*332", h:0, x:0, c:[], k:[[3,3,2]], icon: "star332" },
                { name: "332", h:0, x:0, c:[3,3,2], k:[], icon: "332" },
                { name: "3*2", h:0, x:0, c:[3], k:[[2]], icon: "3star2" }
            ],
            "Spherical (Var)": [
                { name: "*22n", h:0, x:0, c:[], k:[[2, 2, 'n']], icon: "star22n" },
                { name: "22n", h:0, x:0, c:[2, 2, 'n'], k:[], icon: "22n" },
                { name: "2*n", h:0, x:0, c:[2], k:[['n']], icon: "2starn" },
                { name: "n*", h:0, x:0, c:['n'], k:[[]], icon: "nstar" },
                { name: "nx", h:0, x:1, c:['n'], k:[], icon: "nx" },
                { name: "*nn", h:0, x:0, c:[], k:[['n', 'n']], icon: "starnn" },
                { name: "nn", h:0, x:0, c:['n', 'n'], k:[], icon: "nn" }
            ]
        };
    }

    toJSON() {
        return JSON.stringify({
            orbifold: this.modelOrbifold.string,
            regions: this.localRegions,
            globalMotifs: this.globalMotifs // Already in Model FD space
        });
    }
}