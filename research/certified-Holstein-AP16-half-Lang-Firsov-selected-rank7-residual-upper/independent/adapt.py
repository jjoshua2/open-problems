from pathlib import Path
p=Path('audit.cpp');s=p.read_text()
s=s.replace('vector<int> ranks;', 'vector<int> ranks,occ;').replace('fac[7]','fac[8]')
s=s.replace('t[i]=left;assert','t[i]=left;int jpos=count_if(t.begin(),t.end(),[](int x){return x>0;});if(r==7&&jpos>5)return;occ.push_back(jpos);assert').replace('I w=720','I w=5040')
s=s.replace('int main(){','int main(){auto overall=chrono::steady_clock::now();').replace('i<=6','i<=7').replace('7*powers','8*powers')
s=s.replace('array<int,8>off','array<int,9>off').replace('r<=6;r++','r<=7;r++').replace('off[7]=ns.size();','off[8]=ns.size();').replace('n==74613','off[7]==74613&&n==185669')
start=s.index(' I L,pl');end=s.index(' struct Counts',start)
s=s[:start]+''' ifstream b6("../ap16_partial_displacement_rank6_peer/B6.tsv");U b6rows=0;I b6max=0;
 for(int j=off[6];j<off[7];j++)for(int ii=0;ii<C;ii++)if(orbit(j,ii)){
  assert(b6>>packed>>val);assert(packed>>48==(U)masks[canon[ii]]&&abs(val)<=1000000000000LL);
  T tu{};for(int k=0;k<16;k++)tu[k]=(packed>>(3*k))&7;assert(tu==ns[j]);q[(size_t)j*C+ii]=val;b6rows++;b6max=max(b6max,abs(val));}
 assert(!(b6>>extra)&&b6rows==21830340&&b6max==13356025744LL);
 I J,jw[8][8][8][8];ifstream pin("overlap-int.txt");assert(pin>>J);for(auto&x:jw)for(auto&y:x)for(auto&z:y)for(auto&v:z)assert(pin>>v);assert(!(pin>>extra));I mx=0;for(auto&x:jw)for(auto&y:x)for(auto&z:y)for(auto v:z)mx=max(mx,abs(v));
 X bound=X(4)*16*36*mx*10000000000000LL;assert(bound>0&&bound<(X(1)<<125));
 I zn;ifstream zf("zhat.txt");assert(zf>>zn&&zn>0&&zn<(1LL<<48));
 mpz_class znum=zn,den=mpz_class(1)<<48;den*=J;mpz_class halfden=den/2;
 constexpr I DD=16777216,K5=-33250099,K6=-27696809;mpz_class bigD=DD,bigK=K5,bigK6=K6,dB=den*64*bigD;
 auto roundB=[&](X a0,X a1,X b0,X b1,X c0,X c1){mpz_class a=bigD*(mp(a0)*halfden+mp(a1)*znum)+bigK*(mp(b0)*halfden+mp(b1)*znum)+bigK6*(mp(c0)*halfden+mp(c1)*znum);bool neg=a<0;if(neg)a=-a;mpz_class q,r;mpz_fdiv_qr(q.get_mpz_t(),r.get_mpz_t(),a.get_mpz_t(),dB.get_mpz_t());if(2*r>=dB)q++;assert(q.fits_slong_p()&&q<=10000000000000L);return I(neg?-q.get_si():q.get_si());};
''' +s[end:]
s=s.replace('array<size_t,500>','array<size_t,640>')
s=s.replace('if(r<6&&low<=r+1&&r+1<=high)', 'if(r<7&&low<=r+1&&r+1<=high&&(r!=6||occ[j]+(ns[j][h]==0)<=5))')
s=s.replace('int d=lookup.at(base+powers[h.i]*x+powers[h.j]*y);size_t k=slot(h.a,d);I v=pl[0][ri][x],w=pl[1][rj][y];v1-=X(4)*v*w*get(k);count(k,true,v==0||w==0);','if(spect+x+y==7&&occ[j]-(ri>0)-(rj>0)+(x>0)+(y>0)>5)continue;int d=lookup.at(base+powers[h.i]*x+powers[h.j]*y);size_t k=slot(h.a,d);I v=jw[ri][rj][x][y];v1-=X(4)*v*get(k);count(k,true,v==0);')
start=s.index(' array<U,7>');s=s[:start]+''' array<U,8> rc{},ec{};U predicted=0;array<U,7> pc{},ph{},pph{};
 auto choose2=[](int n)->U{return n<2?0:U(n)*(n-1)/2;};
 auto pre=[&](int j,int ii,int o,int low,int high,int branch){
  int r=ranks[j],a=canon[ii];U hop=0,phon=0;
  for(int h=0;h<16;h++){if(ns[j][h]&&low<=r-1&&r-1<=high)phon++;if(r<7&&low<=r+1&&r+1<=high&&(r!=6||occ[j]+(ns[j][h]==0)<=5))phon++;}
  for(auto h:hops[a]){int ri=ns[j][h.i],rj=ns[j][h.j],spect=r-ri-rj,jpos=occ[j]-(ri>0)-(rj>0);if(high==7){assert(low==7);int u=7-spect;hop+=u==0?(jpos<=5):2*(jpos<=4)+(u-1)*(jpos<=3);}else{hop+=choose2(high-spect+2)-choose2(low-spect+1);}}
  predicted+=hop+phon;pc[branch]+=hop+phon;ph[branch]+=hop*o;pph[branch]+=phon*o;
 };
 for(int j=0;j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;int r=ranks[j];rc[r]++;ec[r]+=o;
  if(r==7){pre(j,ii,o,0,4,0);pre(j,ii,o,5,5,1);pre(j,ii,o,6,6,2);pre(j,ii,o,7,7,6);}
  else pre(j,ii,o,7,7,r<5?3:r==5?4:5);}
 assert(rc[6]==21830340&&accumulate(rc.begin(),rc.begin()+7,0ULL)==30018404&&ec[7]==12870ULL*111056);
 assert(predicted<=2350000000ULL);
 assert(ph[0]+ph[1]+ph[2]==17589411840ULL&&ph[3]+ph[4]+ph[5]==17589411840ULL&&ph[6]==21549445632ULL);
 assert(pph[0]+pph[1]+pph[2]==6433146720ULL&&pph[3]+pph[4]+pph[5]==6433146720ULL&&pph[6]==0);
 cout<<"pre-action exact census total raw "<<predicted<<" rank7 "<<rc[7]<<" physical "<<ec[7]<<endl;
 ofstream preo("preflight.json");preo<<"{\\"predictedLinks\\":"<<predicted<<",\\"rank7Rows\\":"<<rc[7]<<",\\"rank7Physical\\":"<<ec[7]<<",\\"branchLinks\\":[";for(int i=0;i<7;i++){if(i)preo<<",";preo<<pc[i];}preo<<"]}\\n";preo.close();
 mpz_class N1=0;array<mpz_class,3> C0{},C1{},R0{},R1{};mpz_class T70=0,T71=0;
 array<Counts,7> cnt{};I bmax=0;U bzeros=0;
 auto start=chrono::steady_clock::now();auto elapsed=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
 ofstream bf("B7.tsv");size_t count7=0;
 for(int j=off[7];j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;size_t s=(size_t)j*C+ii;assert(q[s]==LLONG_MIN);
  array<pair<X,X>,3> av{actions(j,ii,o,0,4,cnt[0]),actions(j,ii,o,5,5,cnt[1]),actions(j,ii,o,6,6,cnt[2])};
  I u=roundB(av[0].first,av[0].second,av[1].first,av[1].second,av[2].first,av[2].second);q[s]=u;bmax=max(bmax,abs(u));bzeros+=(u==0);
  U packed=U(masks[canon[ii]])<<48;for(int h=0;h<16;h++)packed|=U(ns[j][h])<<(3*h);bf<<packed<<'\\t'<<u<<'\\n';
  mpz_class w=o*metric0[j];N1+=w*u*u;for(int i=0;i<3;i++){C0[i]+=w*u*mp(av[i].first);C1[i]+=w*u*mp(av[i].second);}
  if(++count7==65536){double sec=elapsed(),est=2*sec*rc[7]/65536*3+120,used=chrono::duration<double>(chrono::steady_clock::now()-overall).count();cout<<"preflight fixed B sample "<<sec<<" conservative forecast "<<est<<" elapsed "<<used<<endl;assert(est+used<850);ofstream fo("forecast.json");fo<<"{\\"sampleSeconds\\":"<<sec<<",\\"forecastSeconds\\":"<<est<<",\\"elapsed\\":"<<used<<"}\\n";}
 }
 bf.close();assert(bf&&count7==rc[7]&&N1>0&&bmax<=10000000000000LL);
 cout<<"B7 done "<<count7<<" zero "<<bzeros<<" max "<<bmax<<" seconds "<<elapsed()<<endl;
 for(int j=0;j<off[7];j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;I u=get(size_t(j)*C+ii);int i=ranks[j]<5?0:ranks[j]==5?1:2;
  auto [v0,v1]=actions(j,ii,o,7,7,cnt[i+3]);mpz_class w=o*metric0[j];R0[i]+=w*u*mp(v0);R1[i]+=w*u*mp(v1);}
 assert(C0==R0&&C1==R1);
 cout<<"reverse split cross exact match seconds "<<elapsed()<<endl;
 for(int j=off[7];j<n;j++)for(int ii=0;ii<C;ii++){int o=orbit(j,ii);if(!o)continue;I u=get(size_t(j)*C+ii);auto[v0,v1]=actions(j,ii,o,7,7,cnt[6]);mpz_class w=o*metric0[j];T70+=w*u*mp(v0);T71+=w*u*mp(v1);}
 assert(cnt[6].rows==rc[7]&&cnt[6].expanded==ec[7]);U total=0;
 for(int i=0;i<7;i++){auto c=cnt[i];assert(c.hop+c.phon==pc[i]&&c.phop==ph[i]&&c.pphon==pph[i]);total+=c.hop+c.phon;}
 assert(total==predicted);
 mpz_class C0sum=bigD*C0[0]+bigK*C0[1]+bigK6*C0[2],C1sum=bigD*C1[0]+bigK*C1[1]+bigK6*C1[2];assert(C0sum==bigD*R0[0]+bigK*R0[1]+bigK6*R0[2]&&C1sum==bigD*R1[0]+bigK*R1[1]+bigK6*R1[2]);
 ofstream of("moments.json");of<<"{\\"J\\":"<<J<<",\\"N1\\":\\""<<N1<<"\\"";array<string,3> names{"q4","B5","B6"};for(int i=0;i<3;i++)of<<",\\""<<names[i]<<"cross0\\":\\""<<C0[i]<<"\\",\\""<<names[i]<<"cross1\\":\\""<<C1[i]<<"\\",\\""<<names[i]<<"reverse0\\":\\""<<R0[i]<<"\\",\\""<<names[i]<<"reverse1\\":\\""<<R1[i]<<"\\"";of<<",\\"cross0\\":\\""<<C0sum<<"\\",\\"cross1\\":\\""<<C1sum<<"\\",\\"self0\\":\\""<<T70<<"\\",\\"self1\\":\\""<<T71<<"\\",\\"Bmax\\":"<<bmax<<",\\"Bzeros\\":"<<bzeros<<"}\\n";
 ofstream cf("census.json");cf<<"{\\"totalLinks\\":"<<total;
 auto cwrite=[&](string n,Counts c){cf<<",\\""<<n<<"\\":{\\"rows\\":"<<c.rows<<",\\"expanded\\":"<<c.expanded<<",\\"hop\\":"<<c.hop<<",\\"phonon\\":"<<c.phon<<",\\"physicalHop\\":"<<c.phop<<",\\"physicalPhonon\\":"<<c.pphon<<",\\"selfLinks\\":"<<c.self<<",\\"duplicate\\":"<<c.dups<<",\\"zero\\":"<<c.zero<<"}";};
 for(int i=0;i<3;i++){cwrite("B7_to_"+names[i],cnt[i]);cwrite(names[i]+"_to_B7",cnt[i+3]);}cwrite("B7_to_B7",cnt[6]);cf<<"}\\n";
 cout<<"complete independent B7 split cross/self moments and total raw "<<total<<" seconds "<<elapsed()<<endl;
}
'''
p.write_text(s)
