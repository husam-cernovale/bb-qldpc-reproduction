// Standalone second implementation. Uses the JSON only as a claim to verify.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const range = n => Array.from({length:n}, (_, i) => i);
const bit = q => 1n << BigInt(q);
const mask = sites => sites.reduce((v, q) => v ^ bit(q), 0n);
const digest = rows => createHash('sha256').update(JSON.stringify(rows)).digest('hex');
const filename = process.argv[2] ?? 'results/reference.json';
const raw = readFileSync(filename, 'utf8');
const ref = JSON.parse(raw);
assert.ok(Array.isArray(ref) && ref.length === 3, 'expected three records');
// Round-trip the exact pretty-printed format to reject duplicate keys.
assert.ok(raw === JSON.stringify(ref, null, 2) + '\n', 'unexpected JSON encoding');

function fields(obj, names) {
  assert.ok(obj !== null && typeof obj === 'object' && !Array.isArray(obj));
  assert.deepEqual(Object.keys(obj).sort(), names.split(' ').sort(), 'unexpected fields');
}

// These six values pin Python traversal metadata, not the JS lower-bound proof.
const pythonVisits = [[326,321], [52700,50319], [451665,434181]];
for (const [i, record] of ref.entries()) {
  fields(record, 'X Z common_nullity d flipped_failures grid hx_sha256 hz_sha256 k n ' +
                 'parity_failures rank_X rank_Z row_pairs');
  for (const [j, axis] of ['X','Z'].entries()) {
    const item = record[axis];
    fields(item, 'cap distance lower_bound nodes witness' + (i === 0 ? ' enumeration' : ''));
    assert.equal(item.nodes, pythonVisits[i][j], 'unexpected Python visits');
    assert.ok(Array.isArray(item.witness) &&
              item.witness.every((q,k) => Number.isSafeInteger(q) &&
                q >= 0 && q < [72,90,144][i] && (!k || q > item.witness[k-1])),
              'expected a strictly increasing witness within the grid');
    if (i === 0) {
      const e=item.enumeration;
      fields(e, 'by_weight distance distinct groups half_radius halves logical_count logicals ' +
                'multiplicities overlapping_pairs pairs stabilizer_count stabilizers');
      for (const list of [e.logicals, e.stabilizers]) {
        assert.ok(Array.isArray(list) && list.every(Array.isArray), 'invalid support list');
      }
    }
  }
}

// Each permutation stores the unique occupied column of each row.
// Compose the unit shifts repeatedly, then form the inverse permutations for HZ.
function matrices(L, M) {
  const s = L*M, id = range(s);
  const x = id.slice(M).concat(id.slice(0, M));
  const y = id.map(i => (i+1) % M === 0 ? i+1-M : i+1);
  function power(p, exponent) {
    let result = id;
    for (let t=0; t<exponent; t++) result = result.map(q => p[q]);
    return result;
  }
  const A = [power(x, L === 15 ? 9 : 3), y, power(y, 2)];
  const B = L === 15 ? [id, power(x, 2), power(x, 7)] : [power(y, 3), x, power(x, 2)];
  const inverse = p => id.map(i => p.indexOf(i));
  const join = (left, right) => id.map(i =>
    [...left.map(p => p[i]), ...right.map(p => s+p[i])].sort((a,b) => a-b));
  return [join(A,B), join(B.map(inverse), A.map(inverse))];
}

// Forward elimination, pivoting from the least significant column.
function rank(rows, n) {
  const a = rows.slice();
  let r=0;
  for (let j=0; j<n; j++) {
    const b = bit(j);
    let i=r;
    while (i<a.length && !(a[i]&b)) i++;
    if (i === a.length) continue;
    [a[i], a[r]] = [a[r], a[i]];
    for (let t=r+1; t<a.length; t++) if (a[t]&b) a[t] ^= a[r];
    r++;
  }
  return r;
}

function incidence(rows, n) {
  const cols = range(n).map(() => []);
  rows.forEach((row,i) => row.forEach(q => cols[q].push(i)));
  for (const col of cols) assert.equal(col.length, 3);
  return cols;
}

function undetected(rows, v) {
  return rows.every(row => row.filter(q => v & bit(q)).length % 2 === 0);
}

// For 72 sites, sort all half syndromes, then compare all pairs in each run.
// Use augmented ranks to classify each distinct physical support.
function audit72(cols, isLogical, expected) {
  const h = cols.map(mask);
  const halves = [[0n,0n]];
  for (let i=0; i<72; i++) {
    halves.push([h[i], bit(i)]);
    for (let j=0; j<i; j++) {
      const s=h[i]^h[j], v=bit(i)|bit(j);
      halves.push([s,v]);
      for (let k=0; k<j; k++) halves.push([s^h[k], v|bit(k)]);
    }
  }
  halves.sort(([s],[t]) => s<t ? -1 : s>t ? 1 : 0);
  const counts = new Map();
  let groups=0, pairs=0, overlaps=0;
  for (let i=0; i<halves.length; i++) {
    const [s,v] = halves[i];
    if (i===0 || s!==halves[i-1][0]) groups++;
    for (let j=i+1; j<halves.length && halves[j][0]===s; j++) {
      const w=halves[j][1];
      if (v&w) overlaps++;
      pairs++;
      counts.set(v^w, (counts.get(v^w) ?? 0)+1);
    }
  }
  assert.deepEqual([halves.length,groups,pairs,overlaps,counts.size],
                   [expected.halves,expected.groups,expected.pairs,
                    expected.overlapping_pairs,expected.distinct]);
  const logicals=new Set(), stabilizers=new Set();
  for (const [v,c] of counts) {
    assert.equal(c,10);
    assert.equal(v.toString(2).replaceAll('0','').length, 6);
    (isLogical(v) ? logicals : stabilizers).add(v);
  }
  for (const [list, size] of [[expected.logicals,84],[expected.stabilizers,36]]) {
    assert.equal(list.length,size);
    for (const v of list) {
      assert.equal(v.length,6);
      assert.ok(v.every((q,i) => Number.isInteger(q) && q>=0 && q<72 && (!i || q>v[i-1])));
    }
  }
  assert.equal(expected.half_radius,3);
  assert.deepEqual(logicals,new Set(expected.logicals.map(mask)));
  assert.deepEqual(stabilizers,new Set(expected.stabilizers.map(mask)));
  assert.deepEqual([logicals.size,stabilizers.size],[84,36]);
  assert.deepEqual([expected.logical_count,expected.stabilizer_count],[84,36]);
  assert.deepEqual(expected.by_weight,[0,0,0,0,0,120]);
  assert.deepEqual(expected.multiplicities,[10]);
  assert.equal(expected.distance,6);
}

// Independently rule out shorter logicals without any translation reduction.
// Start at EVERY possible least site, maintaining check parities in place.
// Since each column has odd degree, a zero syndrome requires even weight.
function excludeShorter(rows, cols, isLogical, d) {
  const n=cols.length, maxWeight=d-2;
  const odd=new Uint8Array(rows.length), banned=new Uint8Array(n);
  const path=[];
  let visits=0, oddCount=0;
  function toggle(q) {
    for (const c of cols[q]) {
      odd[c] ^= 1;
      oddCount += odd[c] ? 1 : -1;
    }
  }
  function visit() {
    visits++;
    if (!oddCount) {
      assert.ok(!isLogical(mask(path)), 'shorter logical found');
      return;
    }
    if (oddCount > 3*(maxWeight-path.length)) return;
    let c=odd.length-1;
    while (!odd[c]) c--;
    const row=rows[c];
    // Ban earlier alternatives for this node only. Mark by depth for rollback.
    const depth=path.length+1;
    for (let i=row.length-1; i>=0; i--) {
      const q=row[i];
      if (banned[q]) continue;
      banned[q]=depth;
      path.push(q);
      toggle(q);
      visit();
      toggle(q);
      path.pop();
    }
    for (const q of row) if (banned[q]===depth) banned[q]=0;
  }
  for (let q=0; q<n; q++) {
    banned[q]=1;
    path.push(q);
    toggle(q);
    visit();
    toggle(q);
    path.pop();
    assert.equal(oddCount,0);
  }
  return visits;
}

for (const [i,[L,M,d]] of [[6,6,6],[15,3,10],[12,6,12]].entries()) {
  const n=2*L*M, r=ref[i];
  const [hx,hz]=matrices(L,M);
  assert.deepEqual([r.n,r.grid,r.hx_sha256,r.hz_sha256],[n,[L,M],digest(hx),digest(hz)]);
  for (const row of hx) assert.ok(undetected(hz,mask(row)));
  const rx=rank(hx.map(mask),n), rz=rank(hz.map(mask),n);
  const stacked = [...hx.map(v => v.slice(0,3)), ...hx.map(v => v.slice(3).map(q => q-L*M))];
  const nullity = L*M - rank(stacked.map(mask),L*M);
  assert.equal(nullity,r.common_nullity);
  assert.equal(2*nullity,n-rx-rz);
  assert.equal(r.row_pairs,hx.length*hz.length);
  assert.equal(r.parity_failures,0);
  const changed=mask(hx[0]) ^ 1n;
  assert.equal(r.flipped_failures,hz.filter(v => !undetected([v],changed)).length);
  assert.deepEqual([rx,rz,n-rx-rz,d],[r.rank_X,r.rank_Z,r.k,r.d]);
  for (const [axis,same,opposite,base] of [['X',hx,hz,rx],['Z',hz,hx,rz]]) {
    const rows=same.map(mask), cols=incidence(opposite,n);
    const logical = v => rank([...rows,v],n) === base+1;
    const {distance,witness,enumeration} = r[axis];
    assert.equal(distance,d);
    assert.equal(r[axis].lower_bound,d);
    assert.equal(r[axis].cap,d);
    assert.equal(witness.length,d);
    if (n===72) {
      assert.ok(enumeration.logicals.some(v => mask(v) === mask(witness)),
                'witness missing from the logical class');
    }
    assert.ok(undetected(opposite,mask(witness)) && logical(mask(witness)));
    if (n===72) audit72(cols,logical,enumeration);
    const nodes=excludeShorter(opposite,cols,logical,d);
    console.log('PASS n='+n+' '+axis+' rank='+base+' d='+d+' lower-bound nodes='+nodes);
  }
}
