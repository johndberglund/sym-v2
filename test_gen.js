import { GeneratorFactory } from './core/GeneratorFactory.js';
const res = GeneratorFactory.generate({ geometry: 'E', handle: 1, crosscap: 0, cones: [], kalis: [] });
console.log(JSON.stringify(res, null, 2));
