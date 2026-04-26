export class StateManager {
    constructor() {
        // --- The Hierarchy ---
        this.modelOrbifold = null; // The canonical math definition
        this.modelFD = []; // Vertices of the Fundamental Domain [v3, v3, ...]
        this.modelAtoms = []; // List of individual atoms [ [v3, v3, v3], ... ]
        this.homeMat = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; // Model -> Home FD Isometry
        this.yardMats = []; // Immediate neighbor matrices (Generators * Home)
        this.townMats = []; // All visible tile matrices (BFS Result)

        // --- Drawing & Symmetry ---
        this.localRegions = []; // Array of { center, localOrbifold, motifs: [] }
        this.globalMotifs = []; // Drawings not contained in a local symmetry zone
    }

    /**
     * Formalizes the 'Home' FD. 
     * When panning, if a 'Yard' tile center is closer to the screen origin 
     * than the current 'Home', that Yard tile becomes the new Home.
     */
    updateHome(math) {
        const homePos = math.multMatVect(this.homeMat, [1, 0, 0]);
        // Trigger recenter only if Home tile t-value exceeds 1.5 (moved significantly from origin)
        if (homePos[0] < 1.5) return;

        let bestMat = this.homeMat;
        let minT = homePos[0];
        for (const mat of this.yardMats) {
            const pos = math.multMatVect(mat, [1, 0, 0]);
            if (pos[0] < minT - 1e-6) {
                minT = pos[0];
                bestMat = mat;
            }
        }
        this.homeMat = bestMat;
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