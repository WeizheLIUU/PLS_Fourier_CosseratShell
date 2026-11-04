#pragma once
#include <CosseratShell/utils/ShellKgeoKernels.h>
#include <CosseratShell/utils/ShellConstitutive.h>
#include <CosseratShell/utils/ShellParallel.h>
#include <algorithm>
#include <stdexcept>
#include <future>

namespace CosseratShell::shell::mc {
// Gauss--Legendre on [0,1]. Kept independent of Lie transport substeps.
inline std::vector<std::pair<double,double>> gaussRule(unsigned order) {
    if(order==2){const double a=1/std::sqrt(3.);return {{(1-a)/2,.5},{(1+a)/2,.5}};}
    if(order==3){const double a=std::sqrt(3./5.);return {{(1-a)/2,5./18.},{.5,4./9.},{(1+a)/2,5./18.}};}
    if(order==4){const double a=std::sqrt((3+2*std::sqrt(6./5.))/7),b=std::sqrt((3-2*std::sqrt(6./5.))/7);
        const double wa=(18-std::sqrt(30.))/72,wb=(18+std::sqrt(30.))/72;
        return {{(1-a)/2,wa},{(1-b)/2,wb},{(1+b)/2,wb},{(1+a)/2,wa}};}
    throw std::invalid_argument("MC Gauss order must be 2, 3 or 4");
}
// Accurate near zero as well as finite rotation. The direct 1-cos(theta) and
// theta-sin(theta) formulas lose translation derivatives near the rest state.
// Keep this MC-specific so reference rod operators/benchmarks are unchanged.
inline Transform transportExp(const Vec6d& xi,double length) {
    const Vec3d omega=length*xi.head<3>();
    const Mat3d W=hat3(omega),W2=W*W;const double t=omega.squaredNorm();
    double a,b,c;
    if(t<1e-4) {
        a=1.+t*(-1./6.+t*(1./120.+t*(-1./5040.+t/362880.)));
        b=.5+t*(-1./24.+t*(1./720.+t*(-1./40320.+t/3628800.)));
        c=1./6.+t*(-1./120.+t*(1./5040.+t*(-1./362880.+t/39916800.)));
    } else {
        const double angle=std::sqrt(t),halfSine=std::sin(.5*angle);
        a=std::sin(angle)/angle;b=2*halfSine*halfSine/t;c=(1-a)/t;
    }
    Transform result;result.R=Mat3d::Identity()+a*W+b*W2;
    result.r=(Mat3d::Identity()+b*W+c*W2)*(length*xi.tail<3>());return result;
}
// MC transport for a bilinear xi1 field and a prescribed, fixed left boundary.
// Angular-first coordinates throughout. Derivatives are of the discrete Lie
// midpoint/CF4 reconstruction, not finite differences of a continuous solution.
inline Mat6d jacobianSecond(const Vec6d& x, const Vec6d& a, const Vec6d& b)
{
    const auto c = kgeo::detail::rightJacobianCoefficients(x.head<3>().squaredNorm());
    const double ta = 2*x.head<3>().dot(a.head<3>());
    const double tb = 2*x.head<3>().dot(b.head<3>());
    const double tab = 2*a.head<3>().dot(b.head<3>());
    const Mat6d X=adSE3(x), A=adSE3(a), B=adSE3(b);
    Mat6d p=Mat6d::Identity(), pa=Mat6d::Zero(), pb=pa, pab=pa, out=pa;
    for (int j=1;j<5;++j) {
        const Mat6d next=X*p, na=A*p+X*pa, nb=B*p+X*pb;
        const Mat6d nab=A*pb+B*pa+X*pab;
        out += (c[j].second*ta*tb+c[j].first*tab)*next
             + c[j].first*(ta*nb+tb*na)+c[j].value*nab;
        p=next;pa=na;pb=nb;pab=nab;
    }
    return out;
}

// D_x(Jr(x)*b), evaluated as one matrix polynomial rather than six
// independent 6x6 Jacobian derivatives. ad(delta x)*v = -ad(v)*delta x.
inline Mat6d jacobianProductDerivative(const Vec6d& x,const Vec6d& b) {
    const auto c=kgeo::detail::rightJacobianCoefficients(x.head<3>().squaredNorm());
    const Mat6d X=adSE3(x);Vec6d power=b;
    Mat6d derivative=Mat6d::Zero(),out=Mat6d::Zero();
    for(int j=1;j<5;++j) {
        derivative=(X*derivative-adSE3(power)).eval();
        power=(X*power).eval();
        out+=c[j].value*derivative;
        out.leftCols<3>().noalias()+=2*c[j].first*power*x.head<3>().transpose();
    }
    return out;
}

// ad(delta)^T f = transposeAdjointProduct(f)*delta.
inline Mat6d transposeAdjointProduct(const Vec6d& f) {
    Mat6d C=Mat6d::Zero();
    C.topLeftCorner<3,3>()=hat3(f.head<3>());
    C.topRightCorner<3,3>()=hat3(f.tail<3>());
    C.bottomLeftCorner<3,3>()=hat3(f.tail<3>());
    return C;
}
inline Mat6d jacobianTransposeProductDerivative(const Vec6d& x,const Vec6d& f) {
    const auto c=kgeo::detail::rightJacobianCoefficients(x.head<3>().squaredNorm());
    const Mat6d X=adSE3(x).transpose();Vec6d power=f;
    Mat6d derivative=Mat6d::Zero(),out=Mat6d::Zero();
    for(int j=1;j<5;++j) {
        derivative=(X*derivative+transposeAdjointProduct(power)).eval();
        power=(X*power).eval();out+=c[j].value*derivative;
        out.leftCols<3>().noalias()+=2*c[j].first*power*x.head<3>().transpose();
    }
    return out;
}
// Hessian of f^T Jr(x)b. Differentiate the contracted scalar polynomial,
// sharing powers and their first derivatives instead of 21 second-Jr calls.
inline Mat6d jacobianContractedHessian(const Vec6d& x,const Vec6d& b,const Vec6d& f) {
    const auto c=kgeo::detail::rightJacobianCoefficients(x.head<3>().squaredNorm());
    const Mat6d X=adSE3(x);
    std::array<Vec6d,5> p,u;std::array<Mat6d,5> P,U;
    p[0]=b;u[0]=f;P[0].setZero();U[0].setZero();
    for(int j=1;j<5;++j) {
        p[j]=X*p[j-1];P[j]=X*P[j-1]-adSE3(p[j-1]);
        u[j]=X.transpose()*u[j-1];U[j]=X.transpose()*U[j-1]+transposeAdjointProduct(u[j-1]);
    }
    Vec6d t=Vec6d::Zero();t.head<3>()=2*x.head<3>();
    Mat6d tt=t*t.transpose(),dtt=Mat6d::Zero(),result=Mat6d::Zero();
    dtt.topLeftCorner<3,3>()=2*Mat3d::Identity();
    for(int j=1;j<5;++j) {
        Mat6d H=Mat6d::Zero();
        for(int r=0;r<j;++r)
            H-=transposeAdjointProduct(u[j-1-r])*P[r]+adSE3(p[r]).transpose()*U[j-1-r];
        const Vec6d gradient=P[j].transpose()*f;
        result+=c[j].value*H+c[j].first*(t*gradient.transpose()+gradient*t.transpose())
                +f.dot(p[j])*(c[j].second*tt+c[j].first*dtt);
    }
    return result;
}

inline Mat12d material(double E,double nu,double t,double ks,double drilling)
{
    return makeShellMaterialMatrix(E, nu, t, ks, drilling, "six_parameter");
}

struct Shape {
    std::array<unsigned,4> index;
    std::array<double,4> n, dy;
    Vec6d gather(const Eigen::VectorXd& q, bool derivative=false) const {
        Vec6d r=Vec6d::Zero();
        for(int k=0;k<4;++k) r+=(derivative?dy[k]:n[k])*q.segment<6>(6*index[k]);
        return r;
    }
    void scatter(Eigen::VectorXd& q,const Vec6d& r,bool derivative=false) const {
        for(int k=0;k<4;++k) q.segment<6>(6*index[k])+=(derivative?dy[k]:n[k])*r;
    }
};
struct Edge {
    unsigned parent,child;double h;Shape shape;bool output=true;
    Vec6d x,b,w,Aw;
    Mat6d A,J,L;
};
struct Point { unsigned node;Shape shape;double weight,parameterWeight;Vec12d strain,rest,stress;Mat12d constitutive; };
// Only adjacent material rows couple. Keep these blocks compact in the
// simulation; materialize a dense matrix lazily for diagnostics/oracle tests.
struct StripMatrices {
    std::vector<Eigen::MatrixXd> diagonal,upper,lower;
    bool valid=false;
    void reset(unsigned rows,unsigned strips,unsigned width) {
        diagonal.resize(rows);upper.resize(strips);lower.resize(strips);
        for(auto* blocks:{&diagonal,&upper,&lower})for(auto& block:*blocks)block.setZero(width,width);
    }
    const Eigen::MatrixXd& block(unsigned row,unsigned col) const {
        if(row==col)return diagonal[row];
        if(row<upper.size()&&col==(row+1)%diagonal.size())return upper[row];
        return lower[col];
    }
};
class Model {
public:
    unsigned nx,ny,substeps;double length,width;bool periodic,cf4;
    unsigned quadratureOrder=2;
    unsigned integrationLines() const {return quadratureOrder*ny;}
    // Opt-in mixed transverse shear resultant, constant across each strip
    // at an axial quadrature station. Only gamma_2^3 is condensed; geometry,
    // compatibility, membrane, bending, primary shear and mass are unchanged.
    const bool mixedTransverseShear=false;
    unsigned assemblyThreads=1;
    Vec6d seed;Mat12d H;Transform origin;
    // Optional fixed poses at transverse nodes. Each strip uses the same
    // SE(3) boundary interpolation and its exact body derivative for xi2.
    std::vector<Transform> boundaryPoses;
    std::vector<Vec6d> boundarySeeds;
    std::vector<Edge> edges;
    // Allocate contracted geometric Hessians only when exact Kgeo is requested.
    std::vector<Eigen::Matrix<double,18,18>> edgeHessians;
    std::vector<Point> points;
    std::vector<Transform> poses;
    std::vector<Vec6d> transverse;
    Eigen::VectorXd state,residual;
    double energy=0;
    bool geometricReady=false;
    Eigen::MatrixXd materialMatrix,massMatrix;
    Vec6d assembledInertia=Vec6d::Zero(),denseInertia=Vec6d::Zero();
    StripMatrices materialStrips,massStrips,exactStrips,gravityStrips;
    Vec3d assembledGravity=Vec3d::Zero();
    double assembledArealMass=0;

    Model(unsigned ax,unsigned tr,unsigned sub,double l,double w,const Vec6d& s,const Mat12d& h,bool closed=false,const Transform& base=Transform{},bool fourthOrder=false,const std::vector<Transform>& boundary={},unsigned gaussOrder=2,bool mixedShear=false)
        :nx(ax),ny(tr),substeps(sub),length(l),width(w),periodic(closed),cf4(fourthOrder),quadratureOrder(gaussOrder),mixedTransverseShear(mixedShear),seed(s),H(h),origin(base),boundaryPoses(boundary) {
        if(!nx||!ny||!substeps||!(length>0)||!(width>0)) throw std::invalid_argument("Invalid MC grid");
        if(!boundaryPoses.empty()) {
            if(periodic||boundaryPoses.size()!=ny+1)
                throw std::invalid_argument("boundaryPoses requires an open shell and transverseCells+1 fixed poses");
            for(const auto& g:boundaryPoses)
                if(!g.r.allFinite()||!g.R.allFinite()||(g.R.transpose()*g.R-Mat3d::Identity()).norm()>1e-8||std::abs(g.R.determinant()-1.)>1e-8)
                    throw std::invalid_argument("Invalid fixed MC boundary pose");
            for(unsigned j=0;j<ny;++j)
                boundarySeeds.push_back(se3Log(multiply(inverseTransform(boundaryPoses[j]),boundaryPoses[j+1]))*(ny/width));
        }
        if(periodic && (ny<3 || (transportExp(seed,width).R-Mat3d::Identity()).norm()>1e-9 || transportExp(seed,width).r.norm()>1e-9))
            throw std::invalid_argument("Periodic MC boundary must close in SE(3), with at least three cells");
        const auto gauss=gaussRule(quadratureOrder);
        for(unsigned j=0;j<ny;++j) for(const auto& [v,wv]:gauss) {
            const double y=(j+v)*width/ny;
            unsigned parent=poses.size();poses.push_back(boundaryPose(y));transverse.push_back(boundaryStrain(y));
            for(unsigned i=0;i<nx;++i) {
                std::vector<double> stops{1.};for(const auto& g:gauss)stops.push_back(g.first);
                for(unsigned k=1;k<substeps;++k) stops.push_back(double(k)/substeps);
                std::sort(stops.begin(),stops.end());
                stops.erase(std::unique(stops.begin(),stops.end()),stops.end());
                double last=0;
                for(double u:stops) {
                    // For affine PLS within this cell, Gauss CF4 weights reduce
                    // exactly to exp(h/2*xi(1/6))*exp(h/2*xi(5/6)). The order
                    // here is for right multiplication g'=g*hat(xi).
                    for(unsigned stage=0;stage<(cf4?2u:1u);++stage) {
                        Edge e;e.parent=parent;e.child=poses.size();
                        e.h=(u-last)*length/nx/(cf4?2:1);
                        e.shape=shape(i,j,last+(u-last)*(cf4?(stage?5./6.:1./6.):.5),v);
                        e.output=!cf4||stage==1;edges.push_back(e);
                        poses.emplace_back();transverse.emplace_back(Vec6d::Zero());parent=e.child;
                    }
                    const auto gp=std::find_if(gauss.begin(),gauss.end(),[&](const auto& g){return u==g.first;});
                    if(gp!=gauss.end()) {
                        Point p;p.node=parent;p.shape=shape(i,j,u,v);
                        p.weight=p.parameterWeight=length*width*gp->second*wv/(nx*ny);
                        p.constitutive=H;p.rest.setZero();points.push_back(p);
                    }
                    last=u;
                }
            }
        }
    }
    unsigned boundaryStrip(double y) const {
        return std::min(unsigned(std::max(0.,y)*ny/width),ny-1);
    }
    Transform boundaryPose(double y) const {
        if(boundaryPoses.empty())return multiply(origin,transportExp(seed,y));
        const unsigned j=boundaryStrip(y);
        return multiply(boundaryPoses[j],transportExp(boundarySeeds[j],y-j*width/ny));
    }
    Vec6d boundaryStrain(double y) const {
        return boundaryPoses.empty()?seed:boundarySeeds[boundaryStrip(y)];
    }
    unsigned surfaceColumns() const {return edges.size()/(integrationLines()*(cf4?2:1))+1;}
    unsigned dofs() const {return 6*(nx+1)*(periodic?ny:ny+1);}
    Shape shape(unsigned i,unsigned j,double u,double v) const {
        const unsigned next=periodic?(j+1)%ny:j+1;
        Shape s;s.index={j*(nx+1)+i,j*(nx+1)+i+1,next*(nx+1)+i,next*(nx+1)+i+1};
        s.n={(1-u)*(1-v),u*(1-v),(1-u)*v,u*v};
        const double f=ny/width;s.dy={-(1-u)*f,-u*f,(1-u)*f,u*f};return s;
    }
    // Weighted primal projection / its Euclidean transpose. For the supported
    // constant uncoupled shear modulus this is the exact static condensation
    // of integral(p*gamma - p^2/(2*C)) over the transverse Gauss points.
    void projectMixedShear(std::vector<Vec12d>& values,bool dual=false) const {
        if(!mixedTransverseShear)return;
        const unsigned perLine=quadratureOrder*nx;
        for(unsigned j=0;j<ny;++j)for(unsigned a=0;a<perLine;++a){
            double sum=0,weight=0;
            for(unsigned v=0;v<quadratureOrder;++v){const unsigned k=(j*quadratureOrder+v)*perLine+a;
                sum+=(dual?1.:points[k].weight)*values[k][11];weight+=points[k].weight;}
            for(unsigned v=0;v<quadratureOrder;++v){const unsigned k=(j*quadratureOrder+v)*perLine+a;
                values[k][11]=sum/weight*(dual?points[k].weight:1.);}
        }
    }
    void update(const Eigen::VectorXd& q) {
        if(q.size()!=dofs()||!q.allFinite()) throw std::invalid_argument("MC strain size/nonfinite state");
        if(state.size()==q.size()&&(state.array()==q.array()).all()) return;
        state=q;geometricReady=false;
        materialMatrix.resize(0,0);massMatrix.resize(0,0);
        materialStrips.valid=massStrips.valid=exactStrips.valid=gravityStrips.valid=false;
        const unsigned edgesPerLine=edges.size()/integrationLines();
        shell::forEachAssemblyChunk(integrationLines(),std::min(std::max(1u,assemblyThreads),integrationLines()),
            [&](unsigned first,unsigned last) {
            for(unsigned k=first*edgesPerLine;k<last*edgesPerLine;++k) {
            auto& e=edges[k];
            e.x=e.h*e.shape.gather(q);e.b=e.h*e.shape.gather(q,true);
            const Transform step=transportExp(e.x,1.);
            poses[e.child]=multiply(poses[e.parent],step);
            e.A=adjointSE3(inverseTransform(step));e.J=kgeo::rightJacobian(e.x);
            e.Aw=e.A*transverse[e.parent];e.w=e.Aw+e.J*e.b;transverse[e.child]=e.w;
            e.L=adSE3(e.Aw)*e.J+jacobianProductDerivative(e.x,e.b);
        }
        });
        energy=0;std::vector<Vec6d> adj(poses.size(),Vec6d::Zero());residual=Eigen::VectorXd::Zero(dofs());
        if(!mixedTransverseShear){
            for(auto& p:points){p.strain<<p.shape.gather(q),transverse[p.node];const Vec12d error=p.strain-p.rest;
                p.stress=p.weight*p.constitutive*error;energy+=.5*error.dot(p.stress);
                p.shape.scatter(residual,p.stress.head<6>());adj[p.node]+=p.stress.tail<6>();}
        }else{
            std::vector<Vec12d> errors(points.size()),stresses(points.size());
            for(unsigned k=0;k<points.size();++k){auto& p=points[k];p.strain<<p.shape.gather(q),transverse[p.node];errors[k]=p.strain-p.rest;}
            projectMixedShear(errors);
            for(unsigned k=0;k<points.size();++k){const auto& p=points[k];stresses[k]=p.weight*p.constitutive*errors[k];energy+=.5*errors[k].dot(stresses[k]);}
            projectMixedShear(stresses,true);
            for(unsigned k=0;k<points.size();++k){auto& p=points[k];p.stress=stresses[k];
                p.shape.scatter(residual,p.stress.head<6>());adj[p.node]+=p.stress.tail<6>();}
        }
        reverse(adj,residual);
    }
    void setReference(const Eigen::VectorXd& q) {
        state.resize(0);update(q);
        for(auto& p:points) {
            p.rest=p.strain;
            const auto metric=shellReferenceMetric(poses[p.node],p.rest.head<6>(),p.rest.tail<6>());
            if(!metric.valid)throw std::invalid_argument("Degenerate MC reference surface");
            p.weight=p.parameterWeight*metric.areaJacobian;
            p.constitutive=metric.parameterToMaterial.transpose()*H*metric.parameterToMaterial;
            if(mixedTransverseShear){
                if(p.constitutive(11,11)<=0||std::abs(p.constitutive(11,11)-points.front().constitutive(11,11))>1e-10*std::max(1.,H.norm())
                  ||p.constitutive.row(11).head<11>().norm()>1e-10*std::max(1.,H.norm()))
                    throw std::invalid_argument("Mixed shear currently requires constant uncoupled reference gamma_2^3 stiffness");
            }
        }
        state.resize(0);update(q);
    }
    void reverse(std::vector<Vec6d>& adj,Eigen::VectorXd& out) const {
        for(auto it=edges.rbegin();it!=edges.rend();++it) {
            const auto& e=*it;const Vec6d f=adj[e.child];
            e.shape.scatter(out,e.h*e.L.transpose()*f);
            e.shape.scatter(out,e.h*e.J.transpose()*f,true);
            adj[e.parent]+=e.A.transpose()*f;
        }
    }
    void prepareGeometric() {
        if(geometricReady)return;
        edgeHessians.resize(edges.size());
        std::vector<Vec6d> adj(poses.size(),Vec6d::Zero());
        for(const auto& p:points)adj[p.node]+=p.stress.tail<6>();
        for(auto it=edges.rbegin();it!=edges.rend();++it)adj[it->parent]+=it->A.transpose()*adj[it->child];
        shell::forEachAssemblyChunk(edges.size(),std::max(1u,assemblyThreads),[&](unsigned first,unsigned last) {
        for(unsigned index=first;index<last;++index) {
            const auto& e=edges[index];auto& contracted=edgeHessians[index];
            const Vec6d f=adj[e.child];contracted.setZero();
            std::array<Mat6d,6> dJ,dA;
            for(int k=0;k<6;++k) {
                dJ[k]=kgeo::rightJacobianDerivative(e.x,Vec6d::Unit(k));
                dA[k]=-adSE3(e.J.col(k))*e.A;
                contracted.block<1,6>(k,6)=f.transpose()*dJ[k];
                contracted.block<1,6>(k,12)=f.transpose()*dA[k];
            }
            const Mat6d V=adSE3(e.Aw)*e.J;
            Mat6d H=e.J.transpose()*transposeAdjointProduct(f)*V+jacobianContractedHessian(e.x,e.b,f);
            const Vec6d u=adSE3(e.Aw).transpose()*f;
            for(int j=0;j<6;++j)H.col(j)+=dJ[j].transpose()*u;
            contracted.topLeftCorner<6,6>()=.5*(H+H.transpose());
            contracted.block<6,6>(6,0)=contracted.block<6,6>(0,6).transpose();
            contracted.block<6,6>(12,0)=contracted.block<6,6>(0,12).transpose();
        }
        });
        geometricReady=true;
    }
    Eigen::VectorXd tangent(const Eigen::VectorXd& v,bool exact) {
        if(v.size()!=dofs())throw std::invalid_argument("MC direction size");
        if(exact)prepareGeometric();
        std::vector<Vec6d> dw(poses.size(),Vec6d::Zero()), adj=dw;
        for(const auto& e:edges)dw[e.child]=e.A*dw[e.parent]+e.h*(e.L*e.shape.gather(v)+e.J*e.shape.gather(v,true));
        Eigen::VectorXd out=Eigen::VectorXd::Zero(dofs());
        if(!mixedTransverseShear){
            for(const auto& p:points){Vec12d de;de<<p.shape.gather(v),dw[p.node];const Vec12d ds=p.weight*p.constitutive*de;
                p.shape.scatter(out,ds.head<6>());adj[p.node]+=ds.tail<6>();}
        }else{
            std::vector<Vec12d> ds(points.size());
            for(unsigned k=0;k<points.size();++k){const auto& p=points[k];ds[k]<<p.shape.gather(v),dw[p.node];}
            projectMixedShear(ds);
            for(unsigned k=0;k<points.size();++k)ds[k]=(points[k].weight*points[k].constitutive*ds[k]).eval();
            projectMixedShear(ds,true);
            for(unsigned k=0;k<points.size();++k){const auto& p=points[k];
                p.shape.scatter(out,ds[k].head<6>());adj[p.node]+=ds[k].tail<6>();}
        }
        for(auto it=edges.rbegin();it!=edges.rend();++it) {
            const auto& e=*it;Eigen::Matrix<double,18,1> local=Eigen::Matrix<double,18,1>::Zero();
            if(exact) {
                Eigen::Matrix<double,18,1> dv;dv<<e.h*e.shape.gather(v),e.h*e.shape.gather(v,true),dw[e.parent];
                local=edgeHessians[&e-edges.data()]*dv;
            }
            e.shape.scatter(out,e.h*(e.L.transpose()*adj[e.child]+local.head<6>()));
            e.shape.scatter(out,e.h*(e.J.transpose()*adj[e.child]+local.segment<6>(6)),true);
            adj[e.parent]+=e.A.transpose()*adj[e.child]+local.tail<6>();
        }
        return out;
    }
    // Direct assembly on the two adjacent nodal rows of each transverse strip.
    // Prefix Jacobians grow axially, never across unrelated strips. This avoids
    // probing all global columns; the matrix-free callbacks stay independent.
    const StripMatrices& assembleStrips(bool massOnly,const Vec6d& inertia=Vec6d::Zero()) {
        auto& result=massOnly?massStrips:materialStrips;
        if(result.valid&&(!massOnly||(inertia.array()==assembledInertia.array()).all()))return result;
        result.reset(periodic?ny:ny+1,ny,6*(nx+1));
        const unsigned columns=12*(nx+1), edgesPerLine=edges.size()/integrationLines();
        const unsigned pointsPerLine=quadratureOrder*nx;
        if(mixedTransverseShear&&!massOnly){
            // Cross-ray terms cannot use the independent-ray elimination.
            // Assemble projected B matrices within each adjacent-row strip.
            const unsigned half=columns/2;
            for(unsigned j=0;j<ny;++j){
                std::vector<Eigen::MatrixXd> Bs(quadratureOrder*pointsPerLine);
                for(unsigned v=0;v<quadratureOrder;++v){
                    const unsigned line=j*quadratureOrder+v;unsigned a=0;
                    Eigen::MatrixXd B=Eigen::MatrixXd::Zero(6,columns);
                    for(unsigned k=0;k<edgesPerLine;++k){const auto& e=edges[line*edgesPerLine+k];B=(e.A*B).eval();
                        for(int b=0;b<4;++b)B.middleCols<6>((b/2)*half+6*(e.shape.index[b]%(nx+1)))+=e.h*(e.shape.n[b]*e.L+e.shape.dy[b]*e.J);
                        if(a<pointsPerLine&&points[line*pointsPerLine+a].node==e.child){
                            const auto& p=points[line*pointsPerLine+a];auto& full=Bs[v*pointsPerLine+a];full=Eigen::MatrixXd::Zero(12,columns);full.bottomRows<6>()=B;
                            for(int b=0;b<4;++b)full.block<6,6>(0,(b/2)*half+6*(p.shape.index[b]%(nx+1))).diagonal().array()+=p.shape.n[b];
                            ++a;
                        }
                    }
                }
                for(unsigned a=0;a<pointsPerLine;++a){Eigen::RowVectorXd mean=Eigen::RowVectorXd::Zero(columns);double weight=0;
                    for(unsigned v=0;v<quadratureOrder;++v){const double w=points[(j*quadratureOrder+v)*pointsPerLine+a].weight;mean+=w*Bs[v*pointsPerLine+a].row(11);weight+=w;}
                    mean/=weight;for(unsigned v=0;v<quadratureOrder;++v)Bs[v*pointsPerLine+a].row(11)=mean;
                }
                Eigen::MatrixXd local=Eigen::MatrixXd::Zero(columns,columns);
                for(unsigned b=0;b<Bs.size();++b){const auto& p=points[j*quadratureOrder*pointsPerLine+b];local.noalias()+=p.weight*Bs[b].transpose()*p.constitutive*Bs[b];}
                const unsigned next=(j+1)%result.diagonal.size();result.diagonal[j]+=local.topLeftCorner(half,half);result.upper[j]+=local.topRightCorner(half,half);
                result.lower[j]+=local.bottomLeftCorner(half,half);result.diagonal[next]+=local.bottomRightCorner(half,half);
            }
            result.valid=true;return result;
        }
        auto computeLine=[&](unsigned line) {
            // Consecutive exponential stages within a cell touch the same
            // four q nodes. Compose their affine differential maps before the
            // large reverse elimination; stop at every quadrature node/cell.
            struct Segment {Mat6d A;std::array<Mat6d,4> D;Shape shape;unsigned child;};
            std::vector<Segment> segments;segments.reserve(3*nx);
            Segment segment;segment.A.setIdentity();for(auto& d:segment.D)d.setZero();
            unsigned nextPoint=line*pointsPerLine;
            for(unsigned k=0;k<edgesPerLine;++k) {
                const auto& e=edges[line*edgesPerLine+k];
                segment.A=(e.A*segment.A).eval();
                for(int a=0;a<4;++a) {
                    segment.D[a]=(e.A*segment.D[a]).eval();
                    if(massOnly)segment.D[a]+=e.h*e.shape.n[a]*e.J;
                    else segment.D[a]+=e.h*(e.shape.n[a]*e.L+e.shape.dy[a]*e.J);
                }
                const bool atPoint=nextPoint<(line+1)*pointsPerLine&&points[nextPoint].node==e.child;
                const bool cellEnd=k+1==edgesPerLine||edges[line*edgesPerLine+k+1].shape.index[0]!=e.shape.index[0];
                if(atPoint||cellEnd) {
                    segment.shape=e.shape;segment.child=e.child;segments.push_back(segment);
                    segment.A.setIdentity();for(auto& d:segment.D)d.setZero();
                    if(atPoint)++nextPoint;
                }
            }
            // Eliminate transport states backwards. At each node the remaining
            // quadratic is w^T S w / 2 + w^T T q + q^T local q / 2.
            // Substituting w_child=A*w_parent+D*q touches only four q blocks.
            Mat6d S=Mat6d::Zero();
            Eigen::Matrix<double,6,Eigen::Dynamic> T=Eigen::MatrixXd::Zero(6,columns);
            Eigen::MatrixXd local=Eigen::MatrixXd::Zero(columns,columns);
            int pointIndex=int((line+1)*pointsPerLine)-1;
            auto column=[&](const Shape& shape,int a){return 6*((a/2)*(nx+1)+shape.index[a]%(nx+1));};
            for(int k=int(segments.size())-1;k>=0;--k) {
                const auto& e=segments[k];
                if(pointIndex>=int(line*pointsPerLine)&&points[pointIndex].node==e.child) {
                    const auto& p=points[pointIndex--];
                    if(massOnly)S.diagonal()+=p.weight*inertia;
                    else {
                        const Mat12d H=p.weight*p.constitutive;
                        S+=H.bottomRightCorner<6,6>();
                        for(int a=0;a<4;++a) {
                            T.middleCols<6>(column(p.shape,a))+=p.shape.n[a]*H.bottomLeftCorner<6,6>();
                            for(int b=0;b<4;++b)
                                local.block<6,6>(column(p.shape,a),column(p.shape,b))+=p.shape.n[a]*p.shape.n[b]*H.topLeftCorner<6,6>();
                        }
                    }
                }
                const unsigned axial=e.shape.index[0]%(nx+1);
                const unsigned active=6*(nx+1-axial);
                const std::array<unsigned,2> suffix{6*axial,6*(nx+1+axial)};
                std::array<Mat6d,4> D,SD;
                for(int a=0;a<4;++a) {
                    D[a]=e.D[a];
                    SD[a].noalias()=S*D[a];
                    // Earlier axial DOFs cannot enter this backward suffix.
                    for(unsigned start:suffix) {
                        const Eigen::MatrixXd cross=D[a].transpose()*T.middleCols(start,active);
                        local.block(column(e.shape,a),start,6,active)+=cross;
                        local.block(start,column(e.shape,a),active,6)+=cross.transpose();
                    }
                }
                for(int a=0;a<4;++a) {
                    for(int b=0;b<4;++b)
                        local.block<6,6>(column(e.shape,a),column(e.shape,b)).noalias()+=D[a].transpose()*SD[b];
                    T.middleCols<6>(column(e.shape,a))+=SD[a];
                }
                for(unsigned start:suffix)
                    T.middleCols(start,active)=(e.A.transpose()*T.middleCols(start,active)).eval();
                S=(e.A.transpose()*S*e.A).eval();
            }
            return local;
        };
        auto scatterLine=[&](unsigned line,const Eigen::MatrixXd& local) {
            const unsigned row=line/quadratureOrder,next=(row+1)%result.diagonal.size(),half=columns/2;
            result.diagonal[row]+=local.topLeftCorner(half,half);
            result.upper[row]+=local.topRightCorner(half,half);
            result.lower[row]+=local.bottomLeftCorner(half,half);
            result.diagonal[next]+=local.bottomRightCorner(half,half);
        };
        const unsigned workers=std::min(std::max(1u,assemblyThreads),integrationLines());
        if(workers==1) {
            for(unsigned line=0;line<integrationLines();++line)scatterLine(line,computeLine(line));
        } else {
            std::vector<Eigen::MatrixXd> localMatrices(integrationLines());
            std::vector<std::future<void>> tasks;tasks.reserve(workers);
            for(unsigned worker=0;worker<workers;++worker)
                tasks.push_back(std::async(std::launch::async,[&,worker]{
                    for(unsigned line=worker;line<integrationLines();line+=workers)localMatrices[line]=computeLine(line);
                }));
            for(auto& task:tasks)task.get();
            // Deterministic reduction: identical floating-point addition order
            // to the serial branch; no overlapping writes from worker threads.
            for(unsigned line=0;line<integrationLines();++line)scatterLine(line,localMatrices[line]);
        }
        if(massOnly)assembledInertia=inertia;
        result.valid=true;
        return result;
    }
    // Reverse elimination of contracted edge Hessians. w_child is affine in
    // w_parent, so each geometric edge potential has zero w-w block. Only a
    // 6-by-local-DOF cross term must be transported backwards. No global
    // column probes and no global third-order tensor.
    const StripMatrices& assembleExactStrips() {
        if(exactStrips.valid)return exactStrips;
        prepareGeometric();exactStrips=assembleStrips(false);
        const unsigned lines=integrationLines(),steps=edges.size()/lines,half=6*(nx+1),columns=2*half;
        std::vector<Eigen::MatrixXd> localMatrices(lines);
        shell::forEachAssemblyChunk(lines,std::min(std::max(1u,assemblyThreads),lines),[&](unsigned first,unsigned last) {
            for(unsigned line=first;line<last;++line) {
                auto& local=localMatrices[line];local.setZero(columns,columns);
                Eigen::Matrix<double,6,Eigen::Dynamic> T=Eigen::MatrixXd::Zero(6,columns);
                for(int k=int(steps)-1;k>=0;--k) {
                    const unsigned index=line*steps+k;const auto& e=edges[index];const auto& H=edgeHessians[index];
                    const unsigned axial=e.shape.index[0]%(nx+1),active=6*(nx+1-axial);
                    const std::array<unsigned,2> suffix{6*axial,half+6*axial};
                    std::array<unsigned,4> col;
                    for(int a=0;a<4;++a) {
                        col[a]=(a/2)*half+6*(e.shape.index[a]%(nx+1));
                        const Mat6d D=e.h*(e.shape.n[a]*e.L+e.shape.dy[a]*e.J);
                        for(unsigned start:suffix) {
                            const Eigen::MatrixXd cross=D.transpose()*T.middleCols(start,active);
                            local.block(col[a],start,6,active)+=cross;
                            local.block(start,col[a],active,6)+=cross.transpose();
                        }
                    }
                    for(unsigned start:suffix)T.middleCols(start,active)=(e.A.transpose()*T.middleCols(start,active)).eval();
                    for(int a=0;a<4;++a) {
                        T.middleCols<6>(col[a])+=e.h*(e.shape.n[a]*H.block<6,6>(12,0)+e.shape.dy[a]*H.block<6,6>(12,6));
                        for(int b=0;b<4;++b)
                            local.block<6,6>(col[a],col[b])+=e.h*e.h*(
                                e.shape.n[a]*e.shape.n[b]*H.block<6,6>(0,0)
                               +e.shape.n[a]*e.shape.dy[b]*H.block<6,6>(0,6)
                               +e.shape.dy[a]*e.shape.n[b]*H.block<6,6>(6,0));
                    }
                }
            }
        });
        for(unsigned line=0;line<lines;++line) {
            const unsigned row=line/quadratureOrder,next=(row+1)%exactStrips.diagonal.size();const auto& local=localMatrices[line];
            exactStrips.diagonal[row]+=local.topLeftCorner(half,half);
            exactStrips.upper[row]+=local.topRightCorner(half,half);
            exactStrips.lower[row]+=local.bottomLeftCorner(half,half);
            exactStrips.diagonal[next]+=local.bottomRightCorner(half,half);
        }
        return exactStrips;
    }
    const Eigen::MatrixXd& assemble(bool massOnly,const Vec6d& inertia=Vec6d::Zero()) {
        auto& result=massOnly?massMatrix:materialMatrix;
        if(result.rows()==dofs()&&(!massOnly||(inertia.array()==denseInertia.array()).all()))return result;
        const auto& strips=assembleStrips(massOnly,inertia);
        result.setZero(dofs(),dofs());
        const unsigned half=6*(nx+1),rows=strips.diagonal.size();
        for(unsigned row=0;row<rows;++row)result.block(row*half,row*half,half,half)=strips.diagonal[row];
        for(unsigned row=0;row<ny;++row) {
            const unsigned next=(row+1)%rows;
            result.block(row*half,next*half,half,half)=strips.upper[row];
            result.block(next*half,row*half,half,half)=strips.lower[row];
        }
        if(massOnly)denseInertia=inertia;
        return result;
    }
    // Frame grid including all boundaries, using the same axial stage partition
    // as the mechanical Gauss lines. Loads go through MCStrainShellMapping.
    std::vector<Transform> surfaceFrames() const {
        const unsigned count=edges.size()/integrationLines();
        std::vector<Transform> grid;
        grid.reserve((2*ny+1)*surfaceColumns());
        for(unsigned row=0;row<=2*ny;++row) {
            const double y=width*row/(2*ny);
            const unsigned j=std::min(row/2,ny-1);
            const double v=double(row)/2-j;
            Transform g=boundaryPose(y);
            grid.push_back(g);
            for(unsigned k=0;k<count;++k) {
                const auto& edge=edges[k];
                const unsigned i=edge.shape.index[0]%(nx+1);
                const double u=edge.shape.n[1]+edge.shape.n[3];
                g=multiply(g,transportExp(shape(i,j,u,v).gather(state),edge.h));
                if(edge.output)grid.push_back(g);
            }
        }
        return grid;
    }
    std::vector<Vec3d> surfaceGrid() const {
        const auto frames=surfaceFrames();
        std::vector<Vec3d> grid;
        grid.reserve(frames.size());
        for(const auto& g:frames)grid.push_back(g.r);
        return grid;
    }
    std::vector<Vec6d> velocities(const Eigen::VectorXd& v) const {
        std::vector<Vec6d> z(poses.size(),Vec6d::Zero());
        for(const auto& e:edges)z[e.child]=e.A*z[e.parent]+e.h*e.J*e.shape.gather(v);
        return z;
    }
    Eigen::VectorXd project(std::vector<Vec6d> f) const {
        Eigen::VectorXd out=Eigen::VectorXd::Zero(dofs());
        for(auto it=edges.rbegin();it!=edges.rend();++it) {
            const auto& e=*it;e.shape.scatter(out,e.h*e.J.transpose()*f[e.child]);
            f[e.parent]+=e.A.transpose()*f[e.child];
        }
        return out;
    }
    Eigen::VectorXd mass(const Eigen::VectorXd& v,const Vec6d& inertia) const {
        auto z=velocities(v);std::vector<Vec6d> f(poses.size(),Vec6d::Zero());
        for(const auto& p:points)f[p.node]+=p.weight*inertia.cwiseProduct(z[p.node]);
        return project(std::move(f));
    }
    Eigen::VectorXd gravity(const Vec3d& g,double arealMass) const {
        std::vector<Vec6d> f(poses.size(),Vec6d::Zero());
        for(const auto& p:points)f[p.node].tail<3>()+=p.weight*arealMass*poses[p.node].R.transpose()*g;
        return project(std::move(f));
    }
    // Reverse elimination of the force differential. H/T describe the remaining
    // body-wrench derivative; L describes already projected force versus pose.
    // Keeping both cross blocks avoids assuming symmetry in moving body frames.
    const StripMatrices& assembleGravityStrips(const Vec3d& g,double arealMass) {
        if(gravityStrips.valid&&(g.array()==assembledGravity.array()).all()&&arealMass==assembledArealMass)return gravityStrips;
        const unsigned lines=integrationLines(),steps=edges.size()/lines,half=6*(nx+1),columns=2*half;
        gravityStrips.reset(periodic?ny:ny+1,ny,half);
        std::vector<Eigen::MatrixXd> locals(lines);
        shell::forEachAssemblyChunk(lines,std::min(std::max(1u,assemblyThreads),lines),[&](unsigned first,unsigned last) {
            for(unsigned line=first;line<last;++line) {
                auto& G=locals[line];G.setZero(columns,columns);
                Eigen::MatrixXd T=Eigen::MatrixXd::Zero(6,columns),L=Eigen::MatrixXd::Zero(columns,6);
                Mat6d H=Mat6d::Zero();Vec6d f=Vec6d::Zero();
                int point=int((line+1)*quadratureOrder*nx)-1;
                for(int k=int(steps)-1;k>=0;--k) {
                    const auto& e=edges[line*steps+k];
                    if(point>=int(line*quadratureOrder*nx)&&points[point].node==e.child) {
                        const auto& p=points[point--];
                        const Vec3d body=p.weight*arealMass*poses[p.node].R.transpose()*g;
                        f.tail<3>()+=body;H.bottomLeftCorner<3,3>()+=hat3(body);
                    }
                    const Mat6d dJf=jacobianTransposeProductDerivative(e.x,f);
                    const Mat6d local=e.J.transpose()*H*e.J+dJf;
                    const Mat6d left=e.J.transpose()*H*e.A;
                    const Mat6d right=e.A.transpose()*(H-transposeAdjointProduct(f))*e.J;
                    std::array<unsigned,4> col;std::array<double,4> weight;
                    const unsigned axial=e.shape.index[0]%(nx+1),active=6*(nx+1-axial);
                    const std::array<unsigned,2> suffix{6*axial,half+6*axial};
                    for(int a=0;a<4;++a) {
                        col[a]=(a/2)*half+6*(e.shape.index[a]%(nx+1));weight[a]=e.h*e.shape.n[a];
                        for(unsigned start:suffix) {
                            G.block(start,col[a],active,6).noalias()+=weight[a]*L.middleRows(start,active)*e.J;
                            G.block(col[a],start,6,active).noalias()+=weight[a]*e.J.transpose()*T.middleCols(start,active);
                        }
                    }
                    for(unsigned start:suffix) {
                        L.middleRows(start,active)=(L.middleRows(start,active)*e.A).eval();
                        T.middleCols(start,active)=(e.A.transpose()*T.middleCols(start,active)).eval();
                    }
                    for(int a=0;a<4;++a) {
                        L.middleRows<6>(col[a])+=weight[a]*left;
                        T.middleCols<6>(col[a])+=weight[a]*right;
                        for(int b=0;b<4;++b)G.block<6,6>(col[a],col[b])+=weight[a]*weight[b]*local;
                    }
                    H=(e.A.transpose()*H*e.A).eval();f=(e.A.transpose()*f).eval();
                }
            }
        });
        for(unsigned line=0;line<lines;++line) {
            const unsigned row=line/quadratureOrder,next=(row+1)%gravityStrips.diagonal.size();const auto& G=locals[line];
            gravityStrips.diagonal[row]+=G.topLeftCorner(half,half);
            gravityStrips.upper[row]+=G.topRightCorner(half,half);
            gravityStrips.lower[row]+=G.bottomLeftCorner(half,half);
            gravityStrips.diagonal[next]+=G.bottomRightCorner(half,half);
        }
        assembledGravity=g;assembledArealMass=arealMass;gravityStrips.valid=true;return gravityStrips;
    }
    Eigen::VectorXd gravityTangent(const Eigen::VectorXd& v,const Vec3d& g,double arealMass) const {
        const auto z=velocities(v);
        std::vector<Vec6d> f(poses.size(),Vec6d::Zero()),df=f;
        for(const auto& p:points) {
            const Vec3d body=p.weight*arealMass*poses[p.node].R.transpose()*g;
            f[p.node].tail<3>()+=body;
            df[p.node].tail<3>()-=z[p.node].head<3>().cross(body);
        }
        Eigen::VectorXd out=Eigen::VectorXd::Zero(dofs());
        for(auto it=edges.rbegin();it!=edges.rend();++it) {
            const auto& e=*it;const Vec6d dx=e.h*e.shape.gather(v),eta=e.J*dx;
            const Mat6d dJ=kgeo::rightJacobianDerivative(e.x,dx);
            e.shape.scatter(out,e.h*(dJ.transpose()*f[e.child]+e.J.transpose()*df[e.child]));
            df[e.parent]+=e.A.transpose()*(df[e.child]-adSE3(eta).transpose()*f[e.child]);
            f[e.parent]+=e.A.transpose()*f[e.child];
        }
        return out;
    }
};
} // namespace CosseratShell::shell::mc
