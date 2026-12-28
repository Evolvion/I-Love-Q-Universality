/* Static quadrupolar tide and uniform slow rotation. The seven quantities
   evolved here are X, m/(r X), t, v, L, enthalpy drop and baryon integral.
   No server, numerical tables of answers, or external libraries are used. */
'use strict';
const stellarSolver = (() => {
  const input = typeof module === 'undefined' ? stellarMaterial : require('./material.js');
  const {pt, unit, sun, mantle, pressures, laws} = input;
  const [pLight, pHeavy] = pressures;
  const power = 5 / 19;
  const base = y => (1.1 - pt * 5 / 14) * y;
  const sharp = p => base((p / pt) ** power) + p * 5 / 14;
  const stages = {};
  const outer = mantle.map(([lo, gamma, a]) =>
    [lo, p => a * p ** (1 / gamma) + p / (gamma - 1)]);
  stages.sharp = [[pt, sharp], ...outer];
  for (const [law, data] of Object.entries(laws)) {
    const top = pt * (1 + data.width);
    const inner = data.spans.map(([lo, anchor, scale, a, b, c]) => [lo, p => {
      const y = (p / pt) ** power;
      const u = (y - anchor) / scale;
      return base(y) + p * 5 / 14 + (a * u + b) * u + c;
    }]);
    stages[law] = [...inner.reverse(),
      [pt, p => sharp(p) - 0.1 * (top - p) / (top - pt)], ...outer];
  }

  function density(law, p) {
    if (!(p > 0 && p <= pHeavy)) throw RangeError('Outside the pressure range');
    const row = stages[law].find(([lo]) => p >= lo);
    return row[1](p);
  }

  function predict(lambda) {
    if (!Number.isFinite(lambda) || lambda <= 0) throw RangeError('Expected positive Lambda');
    const s = (Math.log(lambda) - 5.5) / 4;
    return {
      I: Math.exp(2.39094 + s * (0.98826 + s * (0.20513 - s * 0.02903))),
      Q: Math.exp(1.55483 + s * (1.26403 + s * (-0.01657 + s * (-0.10051 + 0.04952 * s))))
    };
  }

  function floor(w) {
    const y = 1 - w;
    const a = w ** 4 * (1 + 34*y) / (1 + 40*y);
    const b = w ** 9 * (1 + 9 * w ** 4);
    if (w === 0.75) return Math.min(a,b);
    return w > 0.75 ? a : b;
  }

  // r d/dr = (epsilon+p)g/p d/dl, where l = log(pc/p).
  // Use one side of the material law throughout a step, even at its edges.
  function integrate(law, pc, {full=true, step=1}={}) {
    if (!Object.hasOwn(stages,law) || !Number.isFinite(pc) ||
        pc < pLight || pc > pHeavy || !(step > 0 && step <= 1)) {
      throw RangeError('Pressure or law outside this example');
    }
    const l0 = 1e-8;
    const layers = stages[law].filter(([p]) => p < pc * Math.exp(-l0));
    const ec = layers[0][1](pc);
    const h0 = pc * l0 / (ec+pc);
    const x0 = 2*h0 / (ec/3 + pc);
    const v0 = 5*(ec/3 + pc)/(4*(ec+pc));
    const state = new Float64Array([x0, ec/3 + (layers[0][1](pc*Math.exp(-l0))-ec)/5,
      0.5, v0, 7.5*v0, h0, x0**1.5*(ec+pc)/3]);
    const n = full ? 7 : 2;
    const [k1,k2,k3,k4,tmp] = Array.from({length:5},()=>new Float64Array(n));
    let l = l0, rin, rout, hInner, hOuter;
    let lowA = Infinity, highA = 0, minGap = Infinity, maxQ = 0;
    const samples = [];
    const top = law === 'sharp' ? pt : pt * (1+laws[law].width);

    function rate(p, eos, u, k) {
      const x=u[0], b=u[1], e=eos(p), f=1-2*x*b;
      const g=x*(b+p)/f, mult=p/((e+p)*g);
      k[0]=2*x*mult;
      k[1]=(e-3*b)*mult;
      if (!full) return;
      const t=u[2], v=u[3], L=u[4], a=(e+p)/(b+p), d=(3*b-e)/(b+p);
      const H=1+g+t*g*g*f;
      k[2]=(2/f+t*(-3+2*d+(2+a)*g-2*t))*mult;
      k[3]=(g+(5-d-2*g)*v-4*a*v*v)*mult;
      k[4]=((6-d+(a-2)*g-2*t-8*a*v)*L+24*a*v*v*(H+t/2)+6*g*(H-t/2))*mult;
      k[5]=p/(e+p);
      k[6]=x*Math.sqrt(x)*(e+p)*Math.exp(u[5])*mult/Math.sqrt(f);
    }

    function sample(p, eos) {
      const x=state[0], b=state[1], e=eos(p), r=unit*Math.sqrt(x);
      const z=x*b, Z=z/(1-2*z), u=p/(3*b), q=e/(3*b);
      const w=(1+Z*(1+u)**2/(5*u))**(-1/12);
      const A=(Z*(1+u)+5*u/(1+u))/(1+6*w**12/5);
      lowA=Math.min(lowA,A); highA=Math.max(highA,A);
      minGap=Math.min(minGap,q-floor(w)); maxQ=Math.max(maxQ,q);
      samples.push({r,y:1-w,p,e,q,A,m:r*z/sun});
    }

    for (const [end, eos] of layers) {
      const right=Math.log(pc/end);
      if (full) sample(pc*Math.exp(-l),eos);
      while (l < right) {
        const p=pc*Math.exp(-l);
        // Geometric refinement around the regular centre. In the envelope
        // small density translates into large log pressure steps.
        const cap=p < 1e-14 ? 0.08 : (p < 1e-6 ? 0.02 : 0.005);
        const dl=Math.min(right-l, step*Math.min(cap,0.035*l));
        const mid=pc*Math.exp(-l-dl/2);
        const finish=pc*Math.exp(-l-dl);
        rate(p,eos,state,k1);
        for (let i=0;i<n;++i) tmp[i]=state[i]+dl*k1[i]/2;
        rate(mid,eos,tmp,k2);
        for (let i=0;i<n;++i) tmp[i]=state[i]+dl*k2[i]/2;
        rate(mid,eos,tmp,k3);
        for (let i=0;i<n;++i) tmp[i]=state[i]+dl*k3[i];
        rate(finish,eos,tmp,k4);
        for (let i=0;i<n;++i) state[i]+=dl*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;
        l+=dl;
        if (right-l<1e-14) l=right;
        if (full) sample(finish,eos);
      }
      if (end===top) { rin=unit*Math.sqrt(state[0]); hInner=state[5]; }
      if (end===pt) { rout=unit*Math.sqrt(state[0]); hOuter=state[5]; }
    }
    const [x,b,t,v,L,h,N]=state;
    const R=unit*Math.sqrt(x), c=x*b, M=R*c/sun;
    if (!full) return M;
    const f=1-2*c, g=c/f, xi=1/c-1, D=xi*xi-1, log=-Math.log1p(-2*c);
    const hk=1.5*D*log-3*xi+2*xi/D, vk=6+2/D-3*xi*log;
    const det=vk+t*c*hk;
    const lambda=8*(2*(1-c)-f*t)/(15*c*det);
    const I=1/((6*v/g+2)*c**3);
    const Q=1+8*c**4*(L/g+1-t*(1+c))/(5*det);
    if (![M,R,lambda,I,Q,rin,rout].every(v=>Number.isFinite(v) && v>0) ||
        rout < rin || !(c<0.5)) throw Error('A stellar integration failed');
    return {M,R,c,pc,lambda,I,Q,h,Mb:unit*N*Math.exp(-h)/sun,rin,rout,
            width:rout-rin, lapse:Math.exp(hOuter-hInner),lowA,highA,minGap,maxQ,samples};
  }

  // The chosen monotone branches share their two endpoint masses by
  // construction. Elsewhere shoot independently for each trial mass.
  function pair(law, chosen, step=1) {
    if (!Object.hasOwn(laws,law)) throw RangeError('Choose a continuous layer');
    function star(which) {
      if (chosen==='light' || chosen==='heavy') {
        return integrate(which, chosen==='light'?pLight:pHeavy,{step});
      }
      const target=Number(chosen);
      if (!(target>=1.4 && target<=2.02)) throw RangeError('Mass outside this example');
      let lo=pLight, hi=pHeavy;
      for (let j=0;j<37;j++) {
        const mid=0.5*(lo+hi);
        if (integrate(which,mid,{full:false,step})<target) lo=mid;
        else hi=mid;
      }
      const result=integrate(which,(lo+hi)/2,{step});
      if (Math.abs(result.M-target)>1e-8) throw Error('Target mass unmatched');
      return result;
    }
    return {ref:star('sharp'),alt:star(law)};
  }
  return {pair,integrate,density,floor,predict,pt,pressures};
})();
if (typeof module!=='undefined') module.exports=stellarSolver;
