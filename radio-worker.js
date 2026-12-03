/* Independent, seeded baseband link simulator. Works as a classic browser Worker.
   No packages or external resources. Complex vectors are interleaved [I, Q, ...]. */
(() => {
  'use strict';
  const ROOT_HALF = Math.SQRT1_2;
  const PORTS = [1, 2, 4];
  const newComplex = length => new Float64Array(length * 2);
  const e2 = (r, i) => r*r + i*i;
  const mixSeed = (x, y) => Math.imul(x ^ y, 0x85ebca6b) >>> 0;

  function random(seed) {
    let state = seed >>> 0;
    let spare;
    function uniform() {
      state = (state + 0x6d2b79f5) >>> 0;
      let n = Math.imul(state ^ (state >>> 15), 1 | state);
      n ^= n + Math.imul(n ^ (n >>> 7), 61 | n);
      return ((n ^ (n >>> 14)) >>> 0) / 4294967296;
    }
    function normal() {
      if (spare !== undefined) { const value = spare; spare = undefined; return value; }
      const radius = Math.sqrt(-2 * Math.log(1 - uniform()));
      const phi = 2 * Math.PI * uniform();
      spare = radius * Math.sin(phi);
      return radius * Math.cos(phi);
    }
    return { bit: () => uniform() < 0.5 ? -1 : 1, normal };
  }

  function fillGaussian(v, rng, rms = 1) {
    const sd = rms * ROOT_HALF;
    for (let i=0; i<v.length; i++) v[i] = sd * rng.normal();
  }

  function fade(h, rng, m, n, correlated) {
    fillGaussian(h, rng);
    if (!correlated) return;
    // Two independent first-order spatial filters implement R_ij = 0.7^|i-j|.
    const c = 0.7, innovation = Math.sqrt(1 - c*c);
    for (let r=0; r<n; r++) for (let a=1; a<m; a++) for (let q=0; q<2; q++) {
      const k = 2*(r*m+a)+q;
      h[k] = c*h[k-2] + innovation*h[k];
    }
    for (let r=1; r<n; r++) for (let a=0; a<m; a++) for (let q=0; q<2; q++) {
      const k = 2*(r*m+a)+q;
      h[k] = c*h[k-2*m] + innovation*h[k];
    }
  }

  // Unit-energy DFT pilot columns. S S^H = (slots/ports) I.
  function pilotGrid(ports, slots) {
    const s = newComplex(ports*slots);
    for (let a=0; a<ports; a++) for (let t=0; t<slots; t++) {
      const i = 2*(a*slots+t), angle = 2*Math.PI*a*t/slots;
      s[i] = Math.cos(angle)/Math.sqrt(ports);
      s[i+1] = Math.sin(angle)/Math.sqrt(ports);
    }
    return {ports, slots, s};
  }

  function train(h, out, m, n, reverse, grid, rng, noise) {
    const {ports,slots,s} = grid;
    const observers = reverse ? m : n;
    const ratio = ports/slots;
    out.fill(0);
    for (let r=0; r<observers; r++) for (let t=0; t<slots; t++) {
      let yr = noise*ROOT_HALF*rng.normal(), yi = noise*ROOT_HALF*rng.normal();
      for (let a=0; a<ports; a++) {
        const k = 2*(reverse ? a*m+r : r*m+a), u=2*(a*slots+t);
        yr += h[k]*s[u] - h[k+1]*s[u+1];
        yi += h[k]*s[u+1] + h[k+1]*s[u];
      }
      for (let a=0; a<ports; a++) {
        const k = 2*(reverse ? a*m+r : r*m+a), u=2*(a*slots+t);
        out[k] += ratio*(yr*s[u] + yi*s[u+1]);
        out[k+1] += ratio*(yi*s[u] - yr*s[u+1]);
      }
    }
  }

  // An entry ±k places ±symbol k into a time slot and antenna (one-based).
  const CODES = {
    1: [[1]],
    2: [[1,2],[-2,1]],
    4: [[1,-2,-3,-4],[2,1,-4,3],[3,4,1,-2],[4,-3,2,1]]
  };

  function blockResponses(h, out, m, n) {
    const scale=1/Math.sqrt(m), code=CODES[m];
    for (let t=0; t<m; t++) for (let a=0; a<m; a++) {
      const v=code[t][a], k=Math.abs(v)-1, sign=Math.sign(v)*scale;
      for (let r=0; r<n; r++) {
        const j=2*((t*n+r)*m+k), l=2*(r*m+a);
        out[j]=sign*h[l]; out[j+1]=sign*h[l+1];
      }
    }
  }

  function countBlock(b, w, h, estimate, m, n, values) {
    let errors=0;
    for (let start=0; start<b.length; start+=m) {
      values.fill(0);
      for (let t=0; t<m; t++) for (let r=0; r<n; r++) {
        const j=2*(t*n+r)*m, z=2*((start+t)*n+r);
        let yr=w[z], yi=w[z+1];
        for (let k=0; k<m; k++) {
          yr+=b[start+k]*h[j+2*k]; yi+=b[start+k]*h[j+2*k+1];
        }
        for (let k=0; k<m; k++)
          values[k]+=estimate[j+2*k]*yr+estimate[j+2*k+1]*yi;
      }
      for (let k=0; k<m; k++) errors += (values[k]>=0)!==(b[start+k]>0);
    }
    return errors;
  }

  function graphChannel(ht, h, g, m, n) {
    let score=-1, first=0, second=-1, pr=0, pi=0;
    const power=new Float64Array(m);
    for (let i=0; i<m; i++) {
      for (let r=0; r<n; r++) {
        const k=2*(r*m+i); power[i]+=e2(ht[k],ht[k+1]);
      }
      if(power[i]>score) {score=power[i]; first=i;}
    }
    for(let i=0; i<m; i++) for(let j=i+1; j<m; j++) {
      let re=0, im=0;
      for(let r=0; r<n; r++) {
        const a=2*(r*m+i), b=2*(r*m+j);
        re+=ht[a]*ht[b]+ht[a+1]*ht[b+1];
        im+=ht[a]*ht[b+1]-ht[a+1]*ht[b];
      }
      const edge=(power[i]+power[j])/2+Math.max(Math.abs(re),Math.abs(im));
      if(edge>score) {
        score=edge; first=i; second=j;
        pr=Math.abs(re)>=Math.abs(im)?(re>=0?1:-1):0;
        pi=pr===0?(im>=0?-1:1):0;
      }
    }
    for(let r=0; r<n; r++) {
      const a=2*(r*m+first);
      g[2*r]=h[a]; g[2*r+1]=h[a+1];
      if(second>=0) {
        const b=2*(r*m+second);
        g[2*r]=ROOT_HALF*(h[a]+pr*h[b]-pi*h[b+1]);
        g[2*r+1]=ROOT_HALF*(h[a+1]+pr*h[b+1]+pi*h[b]);
      }
    }
  }

  // Effective noiseless received contribution from each real information bit.
  // m×4 repeats a pair of QPSK symbols across two virtual STLC pairs, so
  // every method delivers exactly one information bit per payload use.
  function lineResponses(h, ht, out, m, n) {
    let f=0;
    for(const v of ht) f+=v*v;
    const scale=(n===1?1:Math.sqrt(n/2))/Math.sqrt(Math.max(f,1e-30));
    if(n===1) {
      let gr=0, gi=0;
      for(let a=0; a<m; a++) {
        const k=2*a;
        gr+=h[k]*ht[k]+h[k+1]*ht[k+1];
        gi+=h[k+1]*ht[k]-h[k]*ht[k+1];
      }
      out[0]=gr*scale; out[1]=gi*scale;
      return;
    }
    out.fill(0);
    for(let bit=0; bit<n; bit++) {
      const ar = n===2 ? +(bit===0) : ROOT_HALF*+(bit===0);
      const ai = n===4 ? ROOT_HALF*+(bit===1) : 0;
      const br = n===2 ? +(bit===1) : ROOT_HALF*+(bit===2);
      const bi = n===4 ? ROOT_HALF*+(bit===3) : 0;
      for(let pair=0; pair<n; pair+=2) for(let a=0; a<m; a++) {
        const k=2*(pair*m+a), l=k+2*m;
        const h0r=ht[k], h0i=-ht[k+1], h1r=ht[l], h1i=-ht[l+1];
        // x1 = conj(ht0) a + conj(ht1) conj(b)
        const x1r=scale*(h0r*ar-h0i*ai+h1r*br+h1i*bi);
        const x1i=scale*(h0r*ai+h0i*ar+h1i*br-h1r*bi);
        // x2 = conj(ht1) conj(a) - conj(ht0) b
        const x2r=scale*(h1r*ar+h1i*ai-h0r*br+h0i*bi);
        const x2i=scale*(h1i*ar-h1r*ai-h0r*bi-h0i*br);
        for(let r=0; r<n; r++) {
          const channel=2*(r*m+a), first=2*((pair*n+r)*n+bit), last=first+2*n*n;
          out[first] += h[channel]*x1r-h[channel+1]*x1i;
          out[first+1] += h[channel]*x1i+h[channel+1]*x1r;
          out[last] += h[channel]*x2r-h[channel+1]*x2i;
          out[last+1] += h[channel]*x2i+h[channel+1]*x2r;
        }
      }
    }
  }

  function countLine(b,w,h,n,y) {
    if(n===1) {
      let errors=0;
      for(let k=0; k<b.length; k++) errors+=((h[0]*b[k]+w[2*k])>=0)!==(b[k]>0);
      return errors;
    }
    let errors=0;
    for(let start=0; start<b.length; start+=n) {
      for(let t=0;t<n;t++) for(let r=0;r<n;r++) {
        const j=2*(t*n+r), z=2*((start+t)*n+r);
        let yr=w[z], yi=w[z+1];
        for(let k=0;k<n;k++) {
          yr+=b[start+k]*h[j*n+2*k]; yi+=b[start+k]*h[j*n+2*k+1];
        }
        y[j]=yr; y[j+1]=yi;
      }
      let ar=0,ai=0,br=0,bi=0;
      for(let i=0;i<n;i+=2) {
        const aa=2*(i*n+i), ab=aa+2, ba=aa+2*n, bb=ba+2;
        ar+=y[aa]+y[bb]; ai+=y[aa+1]-y[bb+1];
        br+=y[ab]-y[ba]; bi-=y[ab+1]+y[ba+1];
      }
      errors+=(ar>=0)!==(b[start]>0);
      if(n===2) errors+=(br>=0)!==(b[start+1]>0);
      else {
        errors+=(ai>=0)!==(b[start+1]>0);
        errors+=(br>=0)!==(b[start+2]>0);
        errors+=(bi>=0)!==(b[start+3]>0);
      }
    }
    return errors;
  }

  function countBeam(b,w,g,estimate,n) {
    let errors=0;
    for(let t=0;t<b.length;t++) {
      let value=0;
      for(let r=0;r<n;r++) {
        const j=2*(t*n+r),k=2*r;
        value+=(b[t]*g[k]+w[j])*estimate[k]+(b[t]*g[k+1]+w[j+1])*estimate[k+1];
      }
      errors+=(value>=0)!==(b[t]>0);
    }
    return errors;
  }

  function newTally(names) {
    return Object.fromEntries(names.map(name=>[name,{errors:0,second:0,errorFrames:0}]));
  }
  function record(tally,name,count) {
    const row=tally[name];
    row.errors+=count; row.second+=count*count; row.errorFrames+=(count>0);
  }
  function finish(tally,frames,payload) {
    const result={};
    for(const [name,row] of Object.entries(tally)) {
      const bits=frames*payload, ber=row.errors/bits;
      const variance=Math.max(0,(row.second-row.errors*row.errors/frames)/(frames-1));
      const se=Math.sqrt(variance/frames)/payload;
      result[name]={errors:row.errors,bits,ber,errorFrames:row.errorFrames,
        se,lo95:Math.max(0,ber-1.96*se),
        hi95:row.errors===0?1-Math.pow(.05,1/frames):Math.min(1,ber+1.96*se)};
    }
    return result;
  }

  function coherent(options,db,rng) {
    const {tx:m,rx:n,frames,payload,channel}=options;
    const lr=2*n, lf=2*Math.max(2,m), total=lr+lf;
    const gp=pilotGrid(n,lr), lp=pilotGrid(n,total), bp=pilotGrid(m,total), fp=pilotGrid(1,lf);
    const noise=10**(-db/20), h0=newComplex(n*m), h=newComplex(n*m);
    const txh=newComplex(n*m), rxh=newComplex(n*m), lh=newComplex(n*m), g=newComplex(n), gh=newComplex(n);
    const trueA=newComplex(m*m*n), estA=newComplex(m*m*n), trueLine=newComplex(n*n*n);
    const b=new Int8Array(payload), w=newComplex(payload*n), values=new Float64Array(m), y=newComplex(n*n);
    const tally=newTally(['stbc','stlc','graph']);
    for(let f=0;f<frames;f++) {
      fade(h0,rng,m,n,channel==='correlated');
      if(channel==='aged'){
        fillGaussian(h,rng);
        for(let k=0;k<h.length;k++) h[k]=.65*h0[k]+Math.sqrt(1-.65**2)*h[k];
      } else h.set(h0);
      train(h0,txh,m,n,true,gp,rng,noise);
      train(h0,lh,m,n,true,lp,rng,noise);
      train(h,rxh,m,n,false,bp,rng,noise);
      graphChannel(txh,h,g,m,n);
      train(g,gh,1,n,false,fp,rng,noise);
      for(let k=0;k<b.length;k++) b[k]=rng.bit();
      fillGaussian(w,rng,noise);
      blockResponses(h,trueA,m,n); blockResponses(rxh,estA,m,n);
      lineResponses(h,lh,trueLine,m,n);
      record(tally,'stbc',countBlock(b,w,trueA,estA,m,n,values));
      record(tally,'stlc',countLine(b,w,trueLine,n,y));
      record(tally,'graph',countBeam(b,w,g,gh,n));
    }
    return {metrics:finish(tally,frames,payload),pilots:total,rate:payload/(payload+total),
      training:{stbc:[0,total],stlc:[total,0],graph:[lr,lf]}};
  }

  function differential(options,db,rng) {
    const {rx:n,frames,payload,channel}=options;
    const alpha=channel==='aged' ? options.alpha : 1;
    const innovation=Math.sqrt(1-alpha*alpha), noise=10**(-db/20);
    const h=newComplex(n),hhat=newComplex(n),old=newComplex(2*n),now=newComplex(2*n),w=newComplex(2*n);
    const tally=newTally(['dstlc','mrc']);
    for(let f=0;f<frames;f++) {
      fade(h,rng,1,n,channel==='correlated');
      fillGaussian(w,rng,noise);
      for(let r=0;r<n;r++) for(let q=0;q<2;q++) {
        const channelIndex=2*r+q, slotIndex=4*r+q;
        old[slotIndex]=h[channelIndex]+w[slotIndex];
        old[slotIndex+2]=h[channelIndex]+w[slotIndex+2];
        hhat[channelIndex]=(old[slotIndex]+old[slotIndex+2])/2;
      }
      let x1=1,x2=1,ed=0,em=0;
      for(let t=0;t<payload;t+=2) {
        if(alpha<1) for(let k=0;k<h.length;k++)
          h[k]=alpha*h[k]+innovation*ROOT_HALF*rng.normal();
        const a=rng.bit(),b=rng.bit();
        const first=ROOT_HALF*(a*x1+b*x2), second=ROOT_HALF*(-b*x1+a*x2);
        x1=first; x2=second;
        fillGaussian(w,rng,noise);
        let sa=0,sb=0,ma=0,mb=0;
        for(let r=0;r<n;r++) {
          const k=4*r,l=2*r;
          for(let q=0;q<2;q++) {
            const j=k+q,hq=h[l+q];
            now[j]=hq*x1+w[j]; now[j+2]=hq*x2+w[j+2];
            // Frobenius match against all four unitary BPSK matrices. The two signs separate.
            sa+=old[j]*now[j]+old[j+2]*now[j+2];
            sb+=old[j+2]*now[j]-old[j]*now[j+2];
            ma+=hhat[l+q]*(hq*a+w[j]); mb+=hhat[l+q]*(hq*b+w[j+2]);
          }
        }
        ed+=((sa>=0)!==(a>0))+((sb>=0)!==(b>0));
        em+=((ma>=0)!==(a>0))+((mb>=0)!==(b>0));
        old.set(now);
      }
      record(tally,'dstlc',ed); record(tally,'mrc',em);
    }
    return {metrics:finish(tally,frames,payload),pilots:2,rate:payload/(payload+2),
      alpha,training:{dstlc:[0,2],mrc:[0,2]}};
  }

  function validate(input) {
    const o={tx:2,rx:2,snr:[-3,0,3,6,9],frames:2048,seed:42,mode:'coherent',
      channel:'static',alpha:.98,payload:32,...input};
    if(!PORTS.includes(o.tx)||!PORTS.includes(o.rx)) throw Error('Each antenna count must be 1, 2 or 4.');
    if(!['coherent','differential'].includes(o.mode)) throw Error('Choose coherent or differential.');
    if(o.mode==='differential' && o.tx!==1) throw Error('Differential STLC here uses one transmit antenna.');
    if(!['static','aged','correlated'].includes(o.channel)) throw Error('Choose static, correlated or aged fading.');
    if(!Array.isArray(o.snr)||o.snr.length<1||o.snr.length>32||o.snr.some(x=>!Number.isFinite(x)||x< -40||x>80))
      throw Error('Supply 1–32 SNR values between −40 and 80 dB.');
    if(!Number.isInteger(o.frames)||o.frames<2||o.frames>65536) throw Error('Choose 2–65,536 frames per point.');
    if(!Number.isInteger(o.payload)||o.payload<4||o.payload>256||o.payload%4)
      throw Error('Payload length must be a multiple of four, from 4 to 256 bits.');
    if(!Number.isSafeInteger(o.seed)) throw Error('Use an integer random seed.');
    if(!Number.isFinite(o.alpha)||o.alpha<0||o.alpha>1) throw Error('Adjacent-block correlation must be between zero and one.');
    return o;
  }

  // A finite-SNR slope is descriptive. Sparse or zero-error points are excluded.
  function measuredSlopes(points) {
    const result={};
    for(const name of Object.keys(points[0].metrics)) {
      const reliable=points.filter(p=>p.metrics[name].errorFrames>=20)
        .sort((a,b)=>a.snrDb-b.snrDb);
      const hi=reliable.at(-1);
      const lo=hi && reliable.filter(p=>p.snrDb<hi.snrDb).at(-1);
      result[name]=lo?{value:10*Math.log10(lo.metrics[name].ber/hi.metrics[name].ber)/(hi.snrDb-lo.snrDb),
        lowDb:lo.snrDb,highDb:hi.snrDb}:null;
    }
    return result;
  }

  function simulate(input,emit) {
    const o=validate(input);
    const points=[];
    let last;
    for(let i=0;i<o.snr.length;i++) {
      const db=o.snr[i];
      let seed=mixSeed(o.seed,Math.round(1e4*db));
      seed=mixSeed(seed,64*o.tx+o.rx);
      const rng=random(seed);
      last=(o.mode==='differential'?differential:coherent)(o,db,rng);
      const point={type:'point',index:i,total:o.snr.length,snrDb:db,...last,payload:o.payload,frames:o.frames};
      points.push(point);
      emit(point);
    }
    emit({type:'done',rate:last.rate,pilots:last.pilots,payload:o.payload,frames:o.frames,
      slopes:measuredSlopes(points),perfectStaticOrder:o.tx*o.rx});
  }

  if(typeof self!=='undefined' && typeof self.postMessage==='function' && typeof document==='undefined') {
    self.onmessage=event=>{
      try{simulate(event.data,message=>self.postMessage(message));}
      catch(error){self.postMessage({type:'error',message:String(error.message||error)});}
    };
  }
  if(typeof module!=='undefined' && module.exports)
    module.exports={simulate,validate};
})();
