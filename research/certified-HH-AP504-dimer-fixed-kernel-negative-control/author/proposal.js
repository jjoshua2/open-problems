
function dimerProjectorNumeric(L,d,R=8){
 const M=L/2,ta=1+d,tb=1-d,p={};
 for(let r=-R;r<R;r++){let v=0;for(let m=0;m<M;m++){let k=2*Math.PI*(m+.5)/M,D=Math.sqrt(ta*ta+tb*tb+2*ta*tb*Math.cos(k));v+=(ta*Math.cos(k*r)+tb*Math.cos(k*(r+1)))/(2*M*D)}p[r]=v}
 let C=Array.from({length:2*R+1},(_,r)=>r===0?.5:r%2===0?0:-(p[(r-1)/2]**2+p[-(r+1)/2]**2)),K=2*(p[0]+p[-1]);return{L,d,R,p,C,K}
}
function dimerEnergy(s,q,U=.025,w=.5,g=.524404424085){let R=q.length-1,A=r=>Math.abs(r)<=R?q[Math.abs(r)]:0,z=0,ph=0,lin=0;for(let r=-R;r<=R+1;r++)z+=(A(r)-A(r-1))**2;for(let r=-R;r<=R;r++){lin+=A(r)*s.C[Math.abs(r)];for(let j=-R;j<=R;j++)ph+=A(r)*A(j)*s.C[Math.abs(r-j)]}return s.L*(-s.K*Math.exp(-z/2)+w*ph-2*g*lin+U/4-g*g/w)}
function dimerLocal(s,U=.025,w=.5,g=.524404424085){let lo=0,hi=g/w;for(let k=0;k<100;k++){let a=(2*lo+hi)/3,b=(lo+2*hi)/3;if(dimerEnergy(s,[a],U,w,g)<dimerEnergy(s,[b],U,w,g))hi=b;else lo=a}let a=(lo+hi)/2;return{a,E:dimerEnergy(s,[a],U,w,g)}}
