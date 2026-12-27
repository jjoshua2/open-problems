function review(raw,expected){
let n=0;const flat=[];
for(let r of raw){if(r.steps!==24000||r.burn!==4000||r.stride!==20||r.n!==1000||r.total!==20000||r.blocks.length!==20)throw Error("metadata");for(let x of r.blocks){if(x.n!==50||x.variants.length!==9||!Number.isFinite(x.E)||!Number.isFinite(x.E2)||x.E2<x.E*x.E/x.n)throw Error("block");for(let [w,y,w2] of x.variants){if(!(w>0&&w2>0&&w2>=w*w/x.n)||!Number.isFinite(y))throw Error("weights")}flat.push(x);n+=x.n;}}
if(raw.map(r=>r.seed).join()!=="12345,23456,34567,45678")throw Error("seed");
const sums=xs=>xs.reduce((a,b)=>a+b,0),mean=xs=>sums(xs)/xs.length;
const sem=xs=>Math.sqrt(sums(xs.map(x=>(x-mean(xs))**2))/(xs.length*(xs.length-1)));
const vals=flat.map(b=>b.E/50),cm=raw.map(r=>mean(r.blocks.map(b=>b.E/50)));
let m=mean(vals),baseline={mean:m,var:sums(flat.map(b=>b.E2))/n-m*m,blockSE:sem(vals),chainSE:sem(cm),means:cm};
let results=raw[0].variants.map((v,i)=>{
 const total=(items,k)=>sums(items.map(b=>b.variants[i][k]));
 const W=total(flat,0),Y=total(flat,1),meanW=W/flat.length,d=Y/W;
 const ratios=flat.map(b=>(b.variants[i][1]-d*b.variants[i][0])/meanW),chain=raw.map(r=>{let w=total(r.blocks,0),y=total(r.blocks,1);return {w,y,d:y/w}});
 const resid=chain.map(c=>(c.y-d*c.w)/(W/4));
 return {...v,delta:d,blockSE:sem(ratios),chainSE:sem(resid),chainDeltas:chain.map(c=>c.d),weightESS:W*W/total(flat,2)}
});
let actual={n,baseline,acceptance:raw.map(r=>r.accepted/r.total),results};
let maxDiff=0;function cmp(a,b){if(typeof a==="number"){if(!Number.isFinite(a)||Math.abs(a-b)>1e-10)throw Error("mismatch "+a+" "+b);maxDiff=Math.max(maxDiff,Math.abs(a-b));}else if(typeof a==="object"){for(let k of Object.keys(a))cmp(a[k],b[k]);}else if(a!==b)throw Error("metadata mismatch")};cmp(actual,expected);return {actual,maxDiff,blocks:flat.length,checks:80*9};}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs'); console.log(JSON.stringify(review(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2));}
