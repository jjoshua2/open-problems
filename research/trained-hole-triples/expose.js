function cross({rs,states0,amp}){
    const cols=amp[0].map(()=>vec(size));
    for(let r=0;r<amp.length;r++){
      const hh=[],pp=[];
      states0[r].forEach((list,s)=>{
        for(let [h,p] of list){
          hh.push(which.get(code(h[0],h[1],h[2]||0,s)));
          pp.push(which.get(code(p[0],p[1],p[2]||0,s)));
        }
      });
      const sign=sortSign(hh)*sortSign(pp);
      const ix=sector[3].get(label(hh,pp));
      if(!ix)continue;
      let k=Math.abs(ix)-1;
      for(let j=0;j<cols.length;j++)cols[j][k]+=amp[r][j]*sign*Math.sign(ix)/Math.sqrt(states[k].size);
    }
    return cols.map(x=>[dot(x,x),((kin+pot*rs)*dot(x,x)+dot(x,action(x,rs)))/(N*rs*rs)]);
  }