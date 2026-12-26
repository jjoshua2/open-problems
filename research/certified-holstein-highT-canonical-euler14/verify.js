// Exact lex-min directed Euler word census. Node JS; no dependencies.
function invariant(c,m){if(!c)throw Error(m);}
function canonical(p,d){
  for(let j=0;j<d.length;j++)for(let i=0;i<j;i++)if(p[i]===p[j]&&d[j]<d[i])
    for(let a=i;a<=j;a++)for(let b=j+1;b<p.length;b++)if(p[a]===p[b])return false;
  return true;
}
function count(B){
  invariant(Number.isInteger(B)&&B>=1&&B<=14,"bad exact count scope");
  const z=4,delta=[1,-1,40,-40],occ=new Uint8Array(1600*z),d=new Uint8Array(B),
    pos=20+40*20,mask=new Uint16Array(1600),hist=Array.from({length:B+1},()=>new Map()),
    C=Array(B+1).fill(0),F=Array(B+1).fill(0);
  mask[pos]=1;
  function go(n,x,w,ban){
    C[n]++;let H=hist[n];H.set(w,(H.get(w)||0)+1);if(n===B)return;
    for(let k=0;k<4;k++){
      let y=x+delta[k],newBan=ban,mx=mask[x]&((1<<n)-1),first=-1;
      while(mx){let bit=mx&-mx,i=31-Math.clz32(bit);mx^=bit;if(d[i]>k){first=i;break;}}
      if(first>=0)newBan|=((1<<(n+1))-1)^((1<<first)-1);
      if(mask[y]&newBan){F[n+1]++;continue;}
      let e=x*4+k,m=++occ[e];d[n]=k;mask[y]|=1<<(n+1);
      go(n+1,y,w*m,newBan);mask[y]^=1<<(n+1);occ[e]--;
    }
  }
  go(0,pos,1,0);
  let fact=1n;
  return hist.map((H,b)=>{
    if(b)fact*=BigInt(b);
    let n=0n;
    for(let [w,c]of H){
      invariant(Number.isSafeInteger(w)&&Number.isSafeInteger(c),"exact integer bound");
      let t=BigInt(w);invariant(fact%t===0n,"multinomial floor");n+=fact/t*BigInt(c);
    }
    invariant([...H.values()].reduce((a,b)=>a+b,0)===C[b],"histogram count");
    return {b,n:String(n),den:String(fact),count:C[b],pruned:F[b],hist:[...H].sort((a,b)=>a[0]-b[0])};
  });
}
function controls(rows){
  let output=[];
  const dirs=[[1,0],[-1,0],[0,1],[0,-1]];
  for(const L of [0,3,4,-1])for(let B=1;B<=7;B++){
    let seen=new Set(),p=[0],d=[],lift=[0],m=new Map(),n=0n,lex=0,words=0,canonLift=0,F=1n;
    for(let i=1;i<=B;i++)F*=BigInt(i);
    const step=(x,k)=>{let a=x%40,b=(x-a)/40;if(x<0){a=((x%40)+40)%40;if(a>20)a-=40;b=(x-a)/40;}else if(a>20){a-=40;b=(x-a)/40;}
      a+=dirs[k][0];b+=dirs[k][1];
      if(L===-1&&(Math.abs(a)>1||Math.abs(b)>1))return null;
      if(L>0){a=(a+L)%L;b=(b+L)%L;}return a+40*b;};
    function go(x,y,j,w){
      if(j===B){
        words++;
        let key=[...m].sort((a,b)=>a[0]-b[0]).map(e=>e.join(':')).join(',');
        const first=!seen.has(key),c=canonical(p,d);
        invariant(first===c,'literal lex-min mismatch L='+L+' B='+B);
        if(c){lex++;seen.add(key);invariant(canonical(lift,d),'canonical quotient not canonical lift');canonLift++;
          invariant(F%BigInt(w)===0n,'weight');n+=F/BigInt(w);}
        return;
      }
      for(let k=0;k<4;k++){
        let xx=step(x,k);if(xx===null)continue;
        let yy=y+dirs[k][0]+40*dirs[k][1],edge=4*x+k,a=(m.get(edge)||0)+1;
        m.set(edge,a);p.push(xx);lift.push(yy);d.push(k);
        go(xx,yy,j+1,w*a);p.pop();lift.pop();d.pop();if(a===1)m.delete(edge);else m.set(edge,a-1);
      }
    }
    go(0,0,0,1);
    invariant(n<=BigInt(rows[B].n),'torus or open weighted count exceeds plane');
    if(L===0)invariant(n===BigInt(rows[B].n)&&lex===rows[B].count,'plane literal exact mismatch');
    output.push({L,B,words,lex,canonLift,n:String(n),den:String(F)});
  }
  // A lex-min open path may have descending final exit; sorting all departures is unsound.
  invariant(canonical([0,-1,0,1],[1,0,0]),"false all-departure sorting");
  invariant(!canonical([0,-1,0,1,0],[1,0,0,1]),"return excursion inversion");
  return output;
}
function thresholds(rows){
  const r=rows[14],N=BigInt(r.n),K=BigInt(r.den),u=577n,v=408n,e=1001n,f=1000n;
  invariant(u*u>2n*v*v&&e>f,"sqrt/eta upper");
  let a=N*(e*u*100n)**14n,b=K*(f*v*523n)**14n;
  invariant(a<b,"T5.23 strict gate");
  // Envelope nonwin at 5.22 even for eta=1 and exact rational sqrt2 lower.
  const l=140n,m=99n;invariant(l*l<2n*m*m,"sqrt lower");
  // 140/99 too loose? compare exact sqrt squared (power14 even).
  invariant(N*2n**7n*100n**14n>K*522n**14n,"T5.22 negative");
  const r12=rows[12];
  invariant(BigInt(r12.n)*(e*u*100n)**12n<BigInt(r12.den)*(f*v*527n)**12n,"T5.27 fallback");
  return {T:"523/100",eta:"1001/1000",sqrt2Upper:"577/408",numerator:String(a),denominator:String(b),marginNumerator:String(b-a),nonwin:"522/100",fallback:"527/100"};
}
function run(B=14){const rows=count(B),control=controls(rows),threshold=B===14?thresholds(rows):null;
 return {rows,control,threshold};}

// Prior unrestricted (all directed words) independent B=12 count, exact Number bound.
function unrestricted12(){
  const B=12,occ=new Uint8Array(6400),delta=[1,-1,40,-40],fact=479001600,root=820;
  invariant(Number.isSafeInteger(fact*4**B),"unrestricted exact integer range");
  let N=0;
  function go(n,x,w){if(n===B){N+=w;return;}
    for(let k=0;k<4;k++){let e=x*4+k,c=++occ[e];go(n+1,x+delta[k],w/c);occ[e]--;}}
  go(0,root,fact);invariant(Number.isSafeInteger(N),"unrestricted total");
  return {b:12,n:String(N),den:String(fact)};
}
function compare(){
 const result=run(14);
 result.old=unrestricted12();
 invariant(BigInt(result.old.n)>BigInt(result.rows[12].n),"canonical improvement");
 return result;
}
if(typeof require!=="undefined" && typeof module!=="undefined" && require.main===module){
 const fs=require("fs");
 const result=compare(),expected=JSON.parse(fs.readFileSync(process.argv[2]||"rows.json","utf8"));
 invariant(JSON.stringify(result)===JSON.stringify(expected),"full exact row/threshold comparison");
 console.log(JSON.stringify({PASS:true,canonical14:result.rows[14].count,literalWords:result.control.reduce((n,r)=>n+r.words,0),threshold:result.threshold}));
}
