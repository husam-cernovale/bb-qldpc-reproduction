// No translation reduction. Every minimum physical support is compared as a BigInt.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
const range = n => Array.from({length:n}, (_, i) => i);
const bit = q => 1n << BigInt(q);
const mask = sites => sites.reduce((v, q) => v ^ bit(q), 0n);
const load = name => JSON.parse(readFileSync((process.argv[2] ?? 'results')+'/'+name,'utf8'));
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

function enumerateAll(rows, cols, isLogical, d) {
  const n=cols.length, maxWeight=d;
  const odd=new Uint8Array(rows.length), banned=new Uint8Array(n);
  const path=[];
  const found=new Set();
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
      const word=mask(path);
      if (isLogical(word)) {
        assert.equal(path.length, d);
        assert.ok(!found.has(word));
        found.add(word);
      }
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
  return {found, visits};
}

function choose(n,k) {
  let a=1n;
  for(let j=1; j<=k; ++j) a=a*BigInt(n-j+1)/BigInt(j);
  return a;
}
function frac(a,b) {
  let x=a, y=b;
  while(y!==0n) [x,y]=[y,x%y];
  return b===x ? String(a/x) : String(a/x)+'/'+String(b/x);
}
const report=load("results.json");
assert.equal(report.length,4);
for(const [idx,[L,M,d,k]] of [[6,6,6,12],[15,3,10,8],[9,6,10,8],[12,6,12,12]].entries()){
  const s=L*M, n=s*2, result=report[idx];
  const [hx,hz]=matrices(L,M);
  assert.equal(n-rank(hx.map(mask),n)-rank(hz.map(mask),n),k);
  assert.deepEqual([result.n,result.k,result.d],[n,k,d]);
  const archive=load('supports-'+n+'.json');
  const union = new Set();
  let both=0;
  for(const [axis, same, opposite] of [['X',hx,hz],['Z',hz,hx]]){
    const rows=same.map(mask), r=rank(rows,n), cols=incidence(opposite,n);
    for(const row of rows) assert.ok(undetected(opposite,row));
    const {found,visits}=enumerateAll(opposite,cols,v=>rank([...rows,v],n)===r+1,d);
    const list=archive[axis];
    assert.equal(list.length,found.size);
    const counts=Array(d+1).fill(0);
    for(const word of list){
      assert.equal(word.length,d);
      assert.ok(word.every((q,j)=>Number.isInteger(q)&&q>=0&&q<n&&(!j||q>word[j-1])));
      const v=mask(word);
      assert.ok(found.delete(v));
      if(union.has(v)) both++;
      union.add(v);
      counts[word.filter(q=>q<s).length]++;
    }
    assert.equal(found.size,0);
    assert.deepEqual(counts,result[axis]);
    console.log('PASS',n,axis,'supports',list.length,'nodes',visits);
  }
  assert.equal(both,result.both);
  // Check uniqueness of a size-d subset in each size-(d+1) superset by
  // ensuring no two distinct supports share a size-(d-1) deletion.
  const deletions=new Set(), h=Array(d+1).fill(0);
  for(const word of union){
    let left=0;
    for(let j=0;j<n;j++) if(word & bit(j)){
      if(j<s) left++;
      const deleted=word ^ bit(j);
      assert.ok(!deletions.has(deleted));
      deletions.add(deleted);
    }
    h[left]++;
  }
  const next=Array(d+2).fill(0);
  h.forEach((count,i)=>{ next[i]+=count*(s-d+i); next[i+1]+=count*(s-i); });
  for (const [w,counts] of [[d,h],[d+1,next]]){
    const total=counts.reduce((a,b)=>a+b,0);
    const risks=counts.map((c,i)=>frac(BigInt(c),choose(s,i)*choose(s,w-i)));
    assert.deepEqual(result.layers[w],{total,counts,risks,uniform:frac(BigInt(total),choose(n,w))});
    console.log('PASS',n,'erasures',w,'uncorrectable',total);
  }
}
