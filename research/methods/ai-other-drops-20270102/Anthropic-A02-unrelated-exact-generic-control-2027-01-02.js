'use strict';
// Unrelated positive mantissa cells. Integer square-root ticks; no floating comparison or target data.
const S=1n<<40n;
function root(n){let lo=0n,hi=n+1n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}return lo}
let p=Array.from({length:129},(_,i)=>root(S*S*128n/BigInt(128+i)));
let maxw=0n,midpass=0,mutantFail=0;
for(let i=0;i<128;i++){
 // Midpoint x=(257+2i)/256. Secant interpolation with lower and upper endpoint ticks.
 // f''<=3/4, hence true secant - 3 h^2/32 <= f <= true secant, h=1/128.
 let X=BigInt(257+2*i),den=2n*S,U=p[i]+p[i+1]+2n;
 let err=(3n*den+32n*128n*128n-1n)/(32n*128n*128n);
 let L=p[i]+p[i+1]-err;
 if(L*L*X<=den*den*256n&&U*U*X>=den*den*256n)midpass++;
 if((p[i]+p[i+1])**2n*X>den*den*256n)mutantFail++;
 let w=U-L;if(w>maxw)maxw=w;
}
let result={midpoints_pass:midpass,omit_curvature_rejected:mutantFail,interval_width_max:Number(maxw)/Number(2n*S),rigorous_global_cell_error:"3/(32*128^2)+2^-40 endpoint roundoff (plus up/down interpolation rounding if implemented)"};
if(midpass!==128||mutantFail!==128)throw Error("generic control failure");
console.log(JSON.stringify(result));
