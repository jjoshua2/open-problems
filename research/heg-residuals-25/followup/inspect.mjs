// Optional analysis of the frozen JSON profiles and Python source constants.
// Run with node followup/inspect.mjs. No fitting or wavefunction execution.
import {readFileSync} from 'node:fs';

function auditRefits(read) {
    // Check the parts changed since the copied states passed derivative tests.
    // This is a static test. It does not run either wavefunction.
    const fail = message => { throw Error(message); };
    const match = (s, pattern) => s.match(pattern) || fail('Missing ' + pattern);
    const same = (a, b) => JSON.stringify(a) === JSON.stringify(b) || fail('Different terms');
    const square = read('adapt30.py'), cube = read('adapt60.py');
    const grid = /\nWEIGHTS = (\[[\s\S]*?\n\])/;
    const scales = /\nSCALES = (\[.*\])/;
    const offset = /\n    u = ([-+\d.e]+) \+ \(power/;
    const radial = /    coeff = np.asarray\((\[.*\])\).reshape\(2,-1\)/;
    const triads = /delta = xp.tanh\(\(\(([-+\d.e]+)\)\*c466 \+ \(([-+\d.e]+)\)\*c888\)\/n\*\*1.5\s+\+ radial\(pos\) - \(([-+\d.e]+)\)\)/;
    const strip2 = s => s.replace(/# Frozen (refitted|primary) correction\./, '#')
        .replace(grid, '').replace(scales, '').replace(offset, '');
    const strip3 = s => s.replace(radial, '').replace(triads, '');
    if (strip2(square) !== strip2(read('square30.py')) ||
        strip3(cube) !== strip3(read('radial60.py'))) fail('Non-coefficient source change');

    // The cube exports the two raw triple coefficients, center and radial vector directly.
    const c = JSON.parse(read('adapt-50.json'));
    const labels = JSON.parse(match(cube, /    labels = (\[.*\])/)[1].replaceAll("'", '"'));
    const [a, b, center] = match(cube, triads).slice(1).map(Number);
    if (![a,b,center].every(Number.isFinite)) fail('Invalid triple or center');
    same(c.features, ['c466','c888', ...['charge','spin'].flatMap(p => labels.map(l => p + l))]);
    same([a,b,...JSON.parse(match(cube, radial)[1])], c.models.full.coef);
    same(center, c.models.full.center);

    // Independently sum the complete signed disk, folding onto absolute indices.
    const d = JSON.parse(read('adapt-38.json'));
    const model = d.models.full;
    const expected = Array.from({length:13}, () => Array(13).fill(0));
    const disk = [];
    for (let x = -12; x <= 12; x++) for (let y = -12; y <= 12; y++) {
        const m = x*x + y*y;
        if (m && m < 169) disk.push([x, y, m]);
    }
    const triples = JSON.parse(match(square, /\nTRIPLES = (\[[\s\S]*?\n\])/)[1]);
    const weights = JSON.parse(match(square, scales)[1]);
    const errors = [];
    let constant = -model.center, count = 0;
    for (const [i, name] of d.features.entries()) {
        const value = model.coef[i];
        if (value === 0) continue;
        if (!name.startsWith('T')) {
            const w = disk.map(([x,y,m]) => name.startsWith('K')
                ? (m > 36 ? Math.max(0, 1 - Math.abs(2*Math.sqrt(m) - Number(name.slice(1)))) : 0)
                : Number('P' + [Math.abs(x),Math.abs(y)].sort((a,b) => a-b).join('') === name));
            const norm = w.reduce((a,b) => a+b, 0);
            if (!norm) fail(name);
            disk.forEach(([x,y],j) => { expected[Math.abs(x)][Math.abs(y)] += value*w[j]/(21*norm); });
            continue;
        }
        // For each real triple, inversion and permutation leave the value invariant.
        const indices = [];
        for (const [j,t] of triples.entries()) {
            if (t.length !== 3 || [0,1].some(k => t.reduce((s,q) => s + q[k], 0) !== 0)) fail('Closure');
            const det = Math.abs(t[0][0]*t[1][1] - t[0][1]*t[1][0]);
            const lengths = t.map(([x,y]) => x*x+y*y).sort((a,b) => a-b);
            if ('T' + [det,...lengths].join('_') === name) indices.push(j);
        }
        if (indices.length !== 4) fail(name);
        count += indices.length;
        const scale = value / (21**1.5 * indices.length);
        constant += 2*value / Math.sqrt(21);
        for (const j of indices) {
            errors.push(Math.abs(scale - weights[j]));
            for (const [x,y] of triples[j]) expected[Math.abs(x)][Math.abs(y)] -= scale;
        }
    }
    same([triples.length, weights.length], [count, count]);
    const actual = JSON.parse(match(square, grid)[1]);
    same(actual.map(row => row.length), expected.map(row => row.length));
    for (const [i,row] of expected.entries())
        for (const [j,x] of row.entries()) errors.push(Math.abs(x - actual[i][j]));
    errors.push(Math.abs(constant - Number(match(square, offset)[1])));
    const maxError = Math.max(...errors);
    if (!(maxError < 1e-15)) fail('Square coefficient discrepancy ' + maxError);
    return {squareScalars: errors.length, maxError, cubicScalars: c.models.full.coef.length + 1, cubicExact: true};
}

function compareBands(read) {
    const rows = [];
    for (const [dim, at40, other, corrected] of [
        [2, [390253, 390254], [380301, 380302], [390270, 390271]],
        [3, [510270, 510271], [500301, 500302], [510280, 510281]]
    ]) {
        const profiles = new Map([...at40, ...other, ...corrected].map(seed => {
            const file = JSON.parse(read('evidence/profile-' + seed + '.json'));
            if (!file.diagnostic_only || file.seed !== seed || file.positions !== (seed >= 510280 ? 65536 : 98304) ||
                (file.train_chains + file.test_chains) * file.draws_per_chain !== file.positions)
                throw Error('Check profile ' + seed);
            return [seed, file.gradients];
        }));
        const bands = Object.keys(profiles.get(at40[0])).filter(k => /^(charge|same|opposite)_h/.test(k));
        // Score a positive or negative coefficient by its least favorable signed
        // downhill slope in chain standard errors. No fit to the corrected runs.
        function rank(seeds, sign) {
            return bands.map(key => {
                const values = seeds.map(s => {
                    const g = profiles.get(s)[key];
                    const se = g.train_chain_se;
                    const z = -sign * g.train / se;
                    if (!(se > 0 && Number.isFinite(z))) throw Error('Invalid slope');
                    return z;
                });
                return {key, worst: Math.min(...values)};
            }).sort((a, b) => b.worst - a.worst);
        }
        const select = seeds => [rank(seeds, 1)[0], rank(seeds, -1)[0]];
        const from40 = select(at40), fromOther = select(other);
        const shared = select([...at40, ...other]);
        // Each feature is divided by its own training SD in its own profile.
        // Bound the estimated chain SE even when gradients share all configurations.
        function evaluate([positive, negative]) {
            return [...profiles].map(([seed, gradients]) => {
                const a = gradients[positive.key], b = gradients[negative.key];
                const slope = a.test - b.test;
                const seMax = a.test_chain_se + b.test_chain_se;
                if (!(a.test_chain_se > 0 && b.test_chain_se > 0 &&
                      Number.isFinite(slope) && Number.isFinite(seMax))) throw Error('Invalid contrast');
                return {seed, slope, seMax, ratio: slope / seMax};
            });
        }
        rows.push({dim, bands: bands.length, from40, fromOther, shared,
                   testFrom40: evaluate(from40), testFromOther: evaluate(fromOther),
                   testShared: evaluate(shared)});
    }
    return rows;
}

function inspect(read) {
    return {refits: auditRefits(read), bands: compareBands(read)};
}

const result = inspect(path => readFileSync(new URL(path, import.meta.url), 'utf8'));
console.log(JSON.stringify(result, null, 2));
