// Patch a smooth equivariant backflow on its output, using physical distances.
// First-order jets with the trace of second derivatives in physical coordinates.
struct Jet {
    double v,g[h],lap;
    Jet(double a=0):v(a),g{},lap(0){}
};
inline Jet operator+(const Jet&a,const Jet&b){
    Jet c(a.v+b.v); c.lap=a.lap+b.lap;
    for(int i=0;i<h;i++)c.g[i]=a.g[i]+b.g[i];
    return c;
}
inline Jet operator*(const Jet&a,const Jet&b){
    Jet c(a.v*b.v); double z=0;
    for(int i=0;i<h;i++){c.g[i]=a.v*b.g[i]+b.v*a.g[i];z+=a.g[i]*b.g[i];}
    c.lap=a.v*b.lap+b.v*a.lap+2*z;
    return c;
}
inline Jet unary(const Jet&a,double v,double q,double r){
    Jet b(v);double z=0;
    for(int i=0;i<h;i++){b.g[i]=q*a.g[i];z+=a.g[i]*a.g[i];}
    b.lap=q*a.lap+r*z;
    return b;
}
inline Jet inv(const Jet&a){
    double b=1/a.v;return unary(a,b,-b*b,2*b*b*b);
}
inline Jet cube(const Jet&a){return a*a*a;}
void patch(Box<D>&cell,double rs,double strength,double scale,const double*x,double*y,
           double J[h][h],double*B){
    struct Edge { int i,j; Jet t,chi; double delta[D]; };
    constexpr double cutoff=1.3;
    vector<Edge> edges;
    vector<Jet> sum(n);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        double v[D],d2=cell.delta(x+D*i,x+D*j,v);
        if(d2>=sq(cutoff))continue;
        Jet t(d2);t.lap=4*D;
        for(int k=0;k<D;k++){t.g[i*D+k]=2*v[k];t.g[j*D+k]=-2*v[k];}
        Jet chi=cube(1.+(-1/sq(cutoff))*t)*inv(t*t);
        sum[i]=sum[i]+chi;sum[j]=sum[j]+chi;
        edges.push_back({i,j,t,chi,{}});
        // Use the original lattice image even when Y is strongly displaced.
        for(int k=0;k<D;k++)edges.back().delta[k]=v[k]+(y[i*D+k]-x[i*D+k])-(y[j*D+k]-x[j*D+k]);
    }
    vector<Jet> change(h);
    for(const Edge&e:edges){
        const Jet&t=e.t;
        double r=sqrt(t.v);
        Jet dist=unary(t,r,.5/r,-.25/(r*t.v));
        Jet denom=1.+scale*dist;
        Jet radial=(.5*strength*(rs/(D+1)-rs/(D-1)))*dist*inv(denom*denom);
        Jet w=inv(1.+t*t*(sum[e.i]+sum[e.j]+(-2.)*e.chi));
        Jet f=radial*cube(1.+(-1/sq(cutoff))*t)*w;
        for(int k=0;k<D;k++){
            int i=e.i*D+k,j=e.j*D+k;Jet a(e.delta[k]);
            for(int l=0;l<h;l++)a.g[l]=J[i][l]-J[j][l];
            a.lap=B[i]-B[j];Jet u=f*a;
            change[i]=change[i]+u;change[j]=change[j]+(-1.)*u;
        }
    }
    for(int i=0;i<h;i++){
        y[i]+=change[i].v;B[i]+=change[i].lap;
        for(int j=0;j<h;j++)J[i][j]+=change[i].g[j];
    }
}
