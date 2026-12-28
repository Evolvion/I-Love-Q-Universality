/* Run with Node. The comparison file comes from the SciPy direct-metric audit. */
'use strict';
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const solver=require('./solver');
const {pair,predict,pt,integrate,density,floor,pressures}=solver;
function near(actual, expected, tolerance, where) {
  assert.ok(Number.isFinite(actual) && Math.abs(actual-expected) < tolerance,
    where+' was '+actual+', expected '+expected+' within '+tolerance);
}
const expected=[
  [1.399557989,11.67579727,301.0235454,11.52456437,5.052261112],
  [2.021831935,11.48127460,21.99566968,6.533675313,2.261857153],
];
const keys=['M','R','lambda','I','Q'];
for(const [i,name] of ['light','heavy'].entries()) {
  for(const layer of ['SLy04','SLy22']) {
    const {ref,alt}=pair(layer,name);
    const fine=integrate(layer,pressures[i],{step:0.5});
    for(const [j,key] of keys.entries()){
      near(ref[key]/expected[i][j],1,1e-8,name+' '+key);
      near(alt[key]/ref[key],1,2e-8,name+' matched '+key);
      near(alt[key]/fine[key],1,2e-8,name+' step-halved '+key);
    }
    const width=layer==='SLy22'?[238.54139,125.27221]:[44.398368,23.407184];
    near(alt.width*1e3,width[i],1e-4,name+' radial width');
    assert.equal(ref.width,0);
    if(layer==='SLy04'){
      for(const key of ['h','Mb']) near(alt[key]/ref[key],1,2e-8,name+' '+key);
    }else{
      near(alt.lapse,1.007482637,1e-8,name+' lapse ratio');
      assert.ok(alt.Mb<ref.Mb);
      assert.ok(i===0?alt.h<ref.h:alt.h>ref.h);
    }
    if(i===0) {
      for(const r of [alt,ref]){
        assert.ok(r.minGap>=-1e-8 && r.highA<9/16 && r.lowA>1/8 && r.maxQ<=1+1e-8);
        const estimate=predict(r.lambda);
        assert.ok(Math.abs(estimate.I/r.I-1)<.0055 && Math.abs(estimate.Q/r.Q-1)<.0099);
      }
    } else assert.ok(ref.highA>9/16);
  }
}
const csv=fs.readFileSync(path.join(__dirname,'../validation/sequence/sequence.csv'),'utf8').trim().split(/\r?\n/);
const cols=csv.shift().split(',');
let trials=0;
let worst=0;
for(const line of csv) {
  const values=line.split(',');
  const row=Object.fromEntries(cols.map((n,i)=>[n,values[i]]));
  const mass=+row.M_solar;
  if (mass<1.4 || mass>2.02) continue;
  const {alt,ref}=pair(row.law,mass);
  near((alt.R-ref.R)*1000,+row.dR_m,2e-5,'radius '+mass);
  for(const [field,col] of Object.entries({lambda:'Lambda2',I:'Ibar',Q:'Qbar',h:'hc',Mb:'Mb'})){
    const value=(alt[field]/ref[field]-1)*1e6;
    const target=+row[col+'_ppm'];
    worst=Math.max(worst,Math.abs(value-target));
    near(value,target,0.008,field+' in ppm '+mass);
  }
  trials++;
}
assert.equal(trials,52);
near(density('sharp',pt),1.1,1e-14,'inner density');
near(density('SLy22',pt),1,1e-14,'continuous density');
near(floor(.75),.75**4*9.5/11,1e-14,'seam');
near(predict(651.93034232).Q,6.4379085329,1e-10,'external quadrupole');
for (const x of [0,-1,Infinity,NaN]) assert.throws(()=>predict(x));
assert.throws(()=>pair('SLy22',2.2));
assert.throws(()=>pair('sharp','light'));
console.log('PASS. Four endpoint comparisons, '+trials+' equal-mass comparisons, maximum change '+worst.toPrecision(3)+' ppm.');
