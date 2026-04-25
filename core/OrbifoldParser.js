export class OrbifoldParser {
    constructor() {
        this.INF = 999999;
    }

    /**
     * Parses the separate inputs from your UI.
     * @param {number} handle - o
     * @param {number} crosscap - x
     * @param {Array} cones - rearrangement allowed
     * @param {Array<Array>} kalis - order preserved
     * @param {number} dots - punctures (used for Rosettes)
     */
    parse(handle, crosscap, cones, kalis, dots = 0) {
        // Cones are canonicalized via sorting
        const sortedCones = [...cones].sort((a, b) => b - a);

        const result = {
            handle, crosscap, dots,
            cones: sortedCones,
            kalis: kalis,
            chi: 2,
            geometry: 'H',
            isRosette: false,
            isValid: true,
            error: ""
        };

        result.chi = this.calculateChi(result);
        result.geometry = this.determineGeometry(result.chi);
        result.isValid = this.validate(result);
        result.string = this.toString(result);
        
        return result;
    }

    calculateChi(res) {
        let chi = 2 - (2 * res.handle) - res.crosscap - res.dots;
        res.cones.forEach(p => chi -= (p === this.INF ? 1 : (p - 1) / p));
        res.kalis.forEach(list => {
            chi -= 1;
            list.forEach(p => chi -= (p === this.INF ? 0.5 : (p - 1) / (2 * p)));
        });
        return chi;
    }

    validate(res) {
        // Bad Orbifold Rules: p, pq, *p, *pq where p != q are illegal
        // unless there are other features (dots/handles/crosscaps)
        if (res.handle === 0 && res.crosscap === 0 && res.dots === 0) {
            // Cone-only check
            if (res.kalis.length === 0) {
                if (res.cones.length === 1) {
                    res.isRosette = true;
                    return true; // Validated as Rosette (n.)
                }
                if (res.cones.length === 2 && res.cones[0] !== res.cones[1]) return this.fail(res, "Bad: pq where p != q");
            }
            // Kali-only check (single boundary)
            if (res.kalis.length === 1 && res.cones.length === 0) {
                const k = res.kalis[0];
                if (k.length === 1) {
                    res.isRosette = true;
                    return true; // Validated as Rosette (*n.)
                }
                if (k.length === 2 && k[0] !== k[1]) return this.fail(res, "Bad: *pq where p != q");
            }
        }
        return true;
    }

    fail(res, msg) {
        res.error = msg;
        return false;
    }

    determineGeometry(chi) {
        const EPS = 1e-7;
        if (chi > EPS) return 'S';
        if (Math.abs(chi) < EPS) return 'E';
        return 'H';
    }

    toString(res) {
        const formatNum = (n) => (n === this.INF ? "∞" : (n > 9 ? `(${n})` : n));
        
        let s = "o".repeat(res.handle);
        res.cones.forEach(n => s += formatNum(n));
        res.kalis.forEach(list => {
            s += "*";
            list.forEach(n => s += formatNum(n));
        });
        const displayDots = (res.isRosette && res.dots === 0) ? 1 : res.dots;
        s += ".".repeat(displayDots) + "×".repeat(res.crosscap);
        return s || "p1";
    }
}