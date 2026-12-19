#define GL_SILENCE_DEPRECATION
#include <OpenGL/OpenGL.h>
// schwarzschild lensing and a thin accretion disk
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <array>

struct Vec { double x, y, z; };
Vec operator+(Vec a, Vec b) { return {a.x+b.x, a.y+b.y, a.z+b.z}; }
Vec operator-(Vec a, Vec b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
Vec operator*(Vec a, double s) { return {a.x*s, a.y*s, a.z*s}; }
Vec operator/(Vec a, double s) { return a*(1.0/s); }
double dot(Vec a, Vec b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
Vec cross(Vec a, Vec b) { return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
double length(Vec a) { return std::sqrt(dot(a,a)); }
Vec unit(Vec a) { return a/length(a); }
// cartesian null-geodesic equation
Vec acceleration(Vec p, double l2) {
    double r = length(p);
    return p * (-3.0*l2 / (r*r*r*r*r));

}

// simple blackbody approximation
Vec blackbody(double kelvin) {
    double t = std::clamp(kelvin, 1000.0, 40000.0) / 100.0;
    double r = t <= 66 ? 255 : 329.698727446 * std::pow(t-60, -0.1332047592);
    double g = t <= 66 ? 99.4708025861*std::log(t)-161.1195681661 : 288.1221695283*std::pow(t-60,-0.0755148492);
    double b = t >= 66 ? 255 : (t <= 19 ? 0 : 138.5177312231*std::log(t-10)-305.0447927307);
    auto linear = [](double c) { return std::pow(std::clamp(c/255.0, 0.0, 1.0), 2.2); };
    return {linear(r), linear(g), linear(b)};

}

double simTime = 0.0;
bool animating = true;
double hash2(double x, double y);
double lattice(double x, double y) { if(!(x>=-128 && x<=127 && y>=-128 && y<=127)) return hash2(x,y); static const auto table=[] { std::array<double,65536> a{}; for(int j=-128;j<128;++j) for(int i=-128;i<128;++i) a[(j+128)*256+i+128]=hash2(i,j); return a; }(); return table[(static_cast<int>(y)+128)*256+static_cast<int>(x)+128]; }

double noise2(double x, double y) {auto hash2=lattice;  double ix=std::floor(x), iy=std::floor(y), fx=x-ix, fy=y-iy; fx=fx*fx*(3.0-2.0*fx); fy=fy*fy*(3.0-2.0*fy); return (1.0-fy)*((1.0-fx)*hash2(ix,iy)+fx*hash2(ix+1.0,iy)) + fy*((1.0-fx)*hash2(ix,iy+1.0)+fx*hash2(ix+1.0,iy+1.0)); }
// thin disk shading with approximate redshift
Vec disk(Vec p, Vec backwards) {
    double r = std::sqrt(p.x*p.x + p.y*p.y);
    double flux = (1.0-std::sqrt(6.0/r)) / (r*r*r);
    Vec tangent = {-p.y/r, p.x/r, 0};
    double speed = std::sqrt(1.0/(r-2.0));
    double gamma = 1.0/std::sqrt(1.0-speed*speed);
    double g = std::sqrt(1.0-2.0/r) / (gamma*(1.0-speed*dot(tangent, unit(backwards)*-1.0)));
    double temperature = 5000.0 * std::pow(std::max(flux/0.00026, 0.0), 0.25) * g;
    double phi = std::atan2(p.y, p.x) - simTime/std::pow(r, 1.5);
    double texture = 0.25 + 0.9*noise2(1.5*r, 3.0*std::cos(phi)+0.6*r) + 0.45*noise2(4.5*r, 7.0*std::sin(phi)-1.2*r);
    // orbiting multi-scale texture
    double u=r*std::cos(phi), v=r*std::sin(phi);
    double clouds=noise2(0.65*u,0.65*v), fine=noise2(2.4*u,2.4*v);
    texture *= 0.55+0.65*clouds+0.3*fine;
    return blackbody(temperature) * (12000.0*flux*std::pow(g,4.0)*texture*std::pow(std::clamp((20.0-r)/5.0,0.0,1.0),2.0));

}
struct DiskData { Vec base; double r, phi0, invPeriod; };
DiskData prepareDisk(Vec p,Vec backwards) {
double r=std::sqrt(p.x*p.x+p.y*p.y), flux=(1.0-std::sqrt(6.0/r))/(r*r*r);
Vec tangent={-p.y/r,p.x/r,0}; double speed=std::sqrt(1.0/(r-2.0)), gamma=1.0/std::sqrt(1.0-speed*speed);
double g=std::sqrt(1.0-2.0/r)/(gamma*(1.0-speed*dot(tangent,unit(backwards)*-1.0)));
double temperature=5000.0*std::pow(std::max(flux/0.00026,0.0),0.25)*g;
Vec base=blackbody(temperature)*(12000.0*flux*std::pow(g,4.0)*std::pow(std::clamp((20.0-r)/5.0,0.0,1.0),2.0));
return {base,r,std::atan2(p.y,p.x),1.0/std::pow(r,1.5)};
}
Vec animateDisk(const DiskData& d) {
    double phi=d.phi0-simTime*d.invPeriod, c=std::cos(phi), s=std::sin(phi), r=d.r;
    double texture=0.25+0.9*noise2(1.5*r,3.0*c+0.6*r)+0.45*noise2(4.5*r,7.0*s-1.2*r);
    double u=r*c,v=r*s; double clouds=noise2(0.65*u,0.65*v), fine=noise2(2.4*u,2.4*v);
    texture*=0.55+0.65*clouds+0.3*fine; return d.base*texture;
}


double hash2(double x, double y) { double h = std::sin(x*127.1+y*311.7)*43758.5453; return h-std::floor(h); }
// deterministic distant star field
Vec sky(Vec ray) {
    Vec d = unit(ray);
    double u = (std::atan2(d.y,d.x)+3.141592653589793)/(2.0*3.141592653589793);
    double v = std::asin(std::clamp(d.z,-1.0,1.0))/3.141592653589793 + 0.5;
    double x = u*1200.0, y = v*600.0, ix = std::floor(x), iy = std::floor(y);
    if (hash2(ix,iy) > 0.003) return {0.0002, 0.0003, 0.0006};
    double dx = x-ix-hash2(ix+19.0,iy+7.0), dy = y-iy-hash2(ix+3.0,iy+67.0);
    double glow = (2.0+6.0*hash2(ix+89,iy+11))*std::exp(-180.0*(dx*dx+dy*dy));
    double warm = hash2(ix+9,iy+41);
    return {glow, glow*(0.72+0.25*warm), glow*(0.55+0.45*warm)};

}

// trace rays backward with velocity verlet
struct RaySample { Vec hit, direction, fixed; bool onDisk; };
RaySample trace(Vec p, Vec direction) {
    Vec radial = unit(p);
    double vr = dot(direction, radial);
    Vec v = radial*vr + (direction-radial*vr)/std::sqrt(1.0-2.0/length(p));
    Vec angular = cross(p,v);
    double l2 = dot(angular,angular);
    for (int i=0; i<1600; ++i) {
    double r = length(p);
    if (r <= 2.01) return {};
    if (r > 70.0 && dot(p,v) > 0) return {{},{},sky(v),false};
    double step = std::clamp(0.035*r, 0.025, 0.55);
    Vec half = v + acceleration(p,l2)*(0.5*step);
    Vec next = p + half*step;
    Vec nextv = half + acceleration(next,l2)*(0.5*step);
    if (p.z*next.z <= 0 && p.z != next.z) { double t=p.z/(p.z-next.z); Vec hit=p+(next-p)*t; double rho=std::sqrt(hit.x*hit.x+hit.y*hit.y); if (rho>=6.0 && rho<=20.0) return {hit,nextv,{},true}; }
    p = next;
    v = nextv;

}
return {};

}
Vec shade(const RaySample& s) { return s.onDisk ? disk(s.hit,s.direction) : s.fixed; }
#define GL_SILENCE_DEPRECATION
#include <GLUT/glut.h>
#include <atomic>
#include <thread>
#include <vector>
#include <mutex>
#include <condition_variable>
#include <functional>

class WorkerPool {
    std::vector<std::thread> threads;
    std::mutex mutex;
    std::condition_variable wake, done;
    std::function<void()> job;
    unsigned generation=0, pending=0;
    bool stopping=false;
    public:
    WorkerPool() { unsigned n=std::max(1u,std::thread::hardware_concurrency()); for(unsigned i=0;i<n;++i) threads.emplace_back([this] { unsigned seen=0; std::unique_lock<std::mutex> lock(mutex); for(;;) { wake.wait(lock,[&]{ return stopping || generation!=seen; }); if(stopping) return; seen=generation; auto work=job; lock.unlock(); work(); lock.lock(); if(--pending==0) done.notify_one(); } }); }
    void run(const std::function<void()>& f) { std::unique_lock<std::mutex> lock(mutex); job=f; pending=threads.size(); ++generation; wake.notify_all(); done.wait(lock,[&]{ return pending==0; }); job={}; }
    ~WorkerPool() { { std::lock_guard<std::mutex> lock(mutex); stopping=true; } wake.notify_all(); for(auto& t:threads) t.join(); }

};
WorkerPool pool;

// cpu preview; drag to orbit, +/- to zoom, s saves ppm
const int W = 960, H = 600;
int winW = 960, winH = 600;
double azimuth = 0.0, elevation = 0.12, radius = 35.0;
std::vector<unsigned char> pixels;
int dragX = 0, dragY = 0;
unsigned char encode(double v) { static const auto lut=[] { std::vector<unsigned char> t(65537); for (int i=0; i<=65536; ++i) { double x=i/16384.0; t[i]=static_cast<unsigned char>(255.0*std::pow(1.0-std::exp(-x*x),1.0/2.2)+0.5); } return t; }(); return lut[static_cast<int>(std::sqrt(std::clamp(v,0.0,16.0))*16384.0+0.5)]; }
// bloom bright linear radiance before tone mapping
void bloom(const std::vector<Vec>& hdr) {
    const int bw = W/4, bh = H/4;
    std::vector<Vec> glow(bw*bh), tmp(bw*bh);
    for (int y=0; y<bh; ++y) for (int x=0; x<bw; ++x) { Vec sum{0,0,0}; for (int j=0; j<4; ++j) for (int i=0; i<4; ++i) { Vec c=hdr[(4*y+j)*W+4*x+i]; double peak=std::max({c.x,c.y,c.z}); sum=sum+c*(std::max(0.0,peak-0.7)/std::max(peak,1e-9)); } glow[y*bw+x]=sum/16.0; }
    const double k[9] = {1,4,7,10,13,10,7,4,1};
    for (int y=0; y<bh; ++y) for (int x=0; x<bw; ++x) { Vec sum{0,0,0}; for (int i=-4; i<=4; ++i) sum=sum+glow[y*bw+std::clamp(x+i,0,bw-1)]*k[i+4]; tmp[y*bw+x]=sum/57.0; }
    for (int y=0; y<bh; ++y) for (int x=0; x<bw; ++x) { Vec sum{0,0,0}; for (int i=-4; i<=4; ++i) sum=sum+tmp[std::clamp(y+i,0,bh-1)*bw+x]*k[i+4]; glow[y*bw+x]=sum/57.0; }
    std::atomic<int> bloomRow{0}; auto finish=[&] { for(;;) { int y=bloomRow.fetch_add(1); if(y>=H) break; for(int x=0;x<W;++x) {
        double fx=(x+0.5)/4.0-0.5, fy=(y+0.5)/4.0-0.5;
        int ix=static_cast<int>(std::floor(fx)), iy=static_cast<int>(std::floor(fy));
        double tx=fx-ix, ty=fy-iy;
        int x0=std::clamp(ix,0,bw-1), x1=std::clamp(ix+1,0,bw-1);
        int y0=std::clamp(iy,0,bh-1), y1=std::clamp(iy+1,0,bh-1);
        Vec a=glow[y0*bw+x0]*(1.0-tx)+glow[y0*bw+x1]*tx;
        Vec b=glow[y1*bw+x0]*(1.0-tx)+glow[y1*bw+x1]*tx;
        Vec c=hdr[y*W+x]+(a*(1.0-ty)+b*ty)*0.35;
        int p=(y*W+x)*3;
        pixels[p]=encode(c.x); pixels[p+1]=encode(c.y); pixels[p+2]=encode(c.z);

    } } };
    pool.run(finish);
}
extern bool orbiting;
void render() {
int t0=glutGet(GLUT_ELAPSED_TIME);
pixels.assign(W*H*3, 0);
std::vector<Vec> hdr(W*H);
// cache geodesics separately from disk animation
static std::vector<RaySample> rays(W*H*2); static std::vector<DiskData> diskCache(W*H*2);
static double lastAz=9999.0, lastEl=9999.0, lastR=9999.0;
bool rebuild=azimuth!=lastAz || elevation!=lastEl || radius!=lastR;
lastAz=azimuth; lastEl=elevation; lastR=radius;
Vec pos = {radius*std::cos(elevation)*std::cos(azimuth), radius*std::cos(elevation)*std::sin(azimuth), radius*std::sin(elevation)};
Vec forward = unit(pos*(-1.0));
Vec baseRight = unit(cross(forward, {0,0,1}));
Vec baseUp = cross(baseRight, forward);
const double roll = 0.16;
Vec right = baseRight*std::cos(roll) + baseUp*std::sin(roll);
Vec up = baseUp*std::cos(roll) - baseRight*std::sin(roll);
const double scale = std::tan(45.0*3.141592653589793/360.0);
    if(orbiting) {
        const int step=2, pw=(W+step-1)/step, ph=(H+step-1)/step;
        static std::vector<RaySample> previewRays(pw*ph); static std::vector<DiskData> previewDisk(pw*ph);
        static double pa=9999, pe=9999, pr=9999;
        bool redo=azimuth!=pa || elevation!=pe || radius!=pr; pa=azimuth; pe=elevation; pr=radius; lastAz=9999;
        std::vector<Vec> small(pw*ph); std::atomic<int> row{0};
        auto coarse=[&]() { for(;;) { int y=row.fetch_add(1); if(y>=ph) break; for(int x=0;x<pw;++x) { int i=y*pw+x; if(redo) { double sx=(2.0*((x+0.5)*step)/W-1.0)*(double(W)/H)*scale; double sy=(2.0*((y+0.5)*step)/H-1.0)*scale; previewRays[i]=trace(pos,unit(forward+right*sx+up*sy)); if(previewRays[i].onDisk) previewDisk[i]=prepareDisk(previewRays[i].hit,previewRays[i].direction); } small[i]=previewRays[i].onDisk ? animateDisk(previewDisk[i]) : previewRays[i].fixed; } } };
        pool.run(coarse); row.store(0);
        auto upscale=[&]() { for(;;) { int y=row.fetch_add(1); if(y>=H) break; double fy=(y+0.5)/step-0.5; int iy=static_cast<int>(std::floor(fy)); int y0=std::clamp(iy,0,ph-1), y1=std::clamp(iy+1,0,ph-1); double ty=fy-iy; for(int x=0;x<W;++x) { double fx=(x+0.5)/step-0.5; int ix=static_cast<int>(std::floor(fx)); int x0=std::clamp(ix,0,pw-1), x1=std::clamp(ix+1,0,pw-1); double tx=fx-ix; Vec a=small[y0*pw+x0]*(1-tx)+small[y0*pw+x1]*tx; Vec b=small[y1*pw+x0]*(1-tx)+small[y1*pw+x1]*tx; hdr[y*W+x]=a*(1-ty)+b*ty; } } };
        pool.run(upscale); bloom(hdr); return;
        }
        std::atomic<int> nextRow{0};
auto worker = [&]() {
    for (;;) {
        int y = nextRow.fetch_add(1);
        if (y >= H) break;
        for (int x = 0; x < W; ++x) {
            int i=2*(y*W+x);
            if (rebuild) { double sx=(2.0*(x+0.25)/W-1.0)*(double(W)/H)*scale; double sy=(2.0*(y+0.25)/H-1.0)*scale; double sub=scale/H; rays[i]=trace(pos,unit(forward+right*sx+up*sy)); rays[i+1]=trace(pos,unit(forward+right*(sx+sub)+up*(sy+sub))); }
if(rebuild) for(int k=i;k<i+2;++k) if(rays[k].onDisk) diskCache[k]=prepareDisk(rays[k].hit,rays[k].direction);
hdr[y*W+x]=((rays[i].onDisk ? animateDisk(diskCache[i]) : rays[i].fixed)+(rays[i+1].onDisk ? animateDisk(diskCache[i+1]) : rays[i+1].fixed))*0.5;

        }
    }
};
pool.run(worker);
int t1=glutGet(GLUT_ELAPSED_TIME); bloom(hdr); int t2=glutGet(GLUT_ELAPSED_TIME); static long a=0,b=0; static int f=0; if(!rebuild) { a+=t1-t0; b+=t2-t1; if(++f==120) { std::cerr << "shade ms " << a/120.0 << " bloom ms " << b/120.0 << '\n'; a=b=f=0; } }
}
bool asciiMode=false, sliderDrag=false, orbiting=false; double asciiQuality=0.65; std::vector<unsigned char> asciiPixels;
void makeAscii() { static const unsigned char glyph[10][7]={{0,0,0,0,0,0,0},{0,0,0,0,0,4,4},{0,4,4,0,4,4,0},{0,0,0,31,0,0,0},{17,2,4,8,17,0,0},{0,4,4,31,4,4,0},{0,0,31,0,31,0,0},{0,21,14,31,14,21,0},{10,31,10,10,31,10,0},{14,17,23,21,23,16,14}}; asciiPixels.assign(W*H*3,0); int cw=4+int((1.0-asciiQuality)*28.0+0.5), ch=(cw*8+3)/6; for(int y=0;y<H;y+=ch) for(int x=0;x<W;x+=cw) { int r=0,g=0,b=0,n=0; for(int j=y;j<std::min(y+ch,H);++j) for(int i=x;i<std::min(x+cw,W);++i) { int p=3*(j*W+i); r+=pixels[p]; g+=pixels[p+1]; b+=pixels[p+2]; ++n; } r/=n; g/=n; b/=n; int k=std::clamp(int((0.2126*r+0.7152*g+0.0722*b)*9.0/255.0+0.5),0,9); for(int dy=0;dy<ch && y+dy<H;++dy) for(int dx=0;dx<cw && x+dx<W;++dx) { int gx=dx*6/cw, gy=7-dy*8/ch; int hits=0, total=1; if(cw<6) { int x0=dx*6/cw, x1=(dx+1)*6/cw, y0=dy*8/ch, y1=(dy+1)*8/ch; total=(x1-x0)*(y1-y0); for(int yy=y0;yy<y1;++yy) for(int xx=x0;xx<x1;++xx) if(xx<5 && 7-yy<7 && (glyph[k][7-yy] & (1<<(4-xx)))) ++hits; } else if(gx<5 && gy<7 && (glyph[k][gy] & (1<<(4-gx)))) hits=1; if(hits) { int p=3*((y+dy)*W+x+dx); asciiPixels[p]=r*hits/total; asciiPixels[p+1]=g*hits/total; asciiPixels[p+2]=b*hits/total; } } } }
void drawControls() {
    glPixelZoom(1,1); glMatrixMode(GL_PROJECTION); glPushMatrix(); glLoadIdentity(); glOrtho(0,winW,0,winH,-1,1);
    glMatrixMode(GL_MODELVIEW); glPushMatrix(); glLoadIdentity();
    glColor3ub(28,31,38); glRecti(winW-110,winH-38,winW-10,winH-10);
    glColor3ub(196,195,188); glBegin(GL_LINE_LOOP); glVertex2i(winW-110,winH-38); glVertex2i(winW-10,winH-38); glVertex2i(winW-10,winH-10); glVertex2i(winW-110,winH-10); glEnd();
    glColor3ub(244,231,203); glRasterPos2i(winW-100,winH-29); const char* label=asciiMode ? "ASCII ON" : "ASCII OFF"; for(const char* p=label;*p;++p) glutBitmapCharacter(GLUT_BITMAP_8_BY_13,*p);
    if(asciiMode) {
        glColor3ub(28,31,38); glRecti(winW-178,winH-82,winW-10,winH-44);
        glColor3ub(220,215,202); glRasterPos2i(winW-168,winH-68); const char* q="Quality"; for(const char* p=q;*p;++p) glutBitmapCharacter(GLUT_BITMAP_8_BY_13,*p);
        glColor3ub(100,100,103); glRecti(winW-100,winH-65,winW-22,winH-61);
        int knob=winW-100+int(78*asciiQuality+0.5); glColor3ub(239,190,120); glRecti(knob-4,winH-70,knob+4,winH-56);
        }
        glPopMatrix(); glMatrixMode(GL_PROJECTION); glPopMatrix(); glMatrixMode(GL_MODELVIEW);
        }
void display() { if (asciiMode) makeAscii(); static GLuint tex=0; if (!tex) { glGenTextures(1,&tex); glBindTexture(GL_TEXTURE_2D,tex); glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MIN_FILTER,GL_LINEAR); glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MAG_FILTER,GL_LINEAR); glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_S,GL_CLAMP_TO_EDGE); glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_T,GL_CLAMP_TO_EDGE); glTexImage2D(GL_TEXTURE_2D,0,GL_RGB,W,H,0,GL_RGB,GL_UNSIGNED_BYTE,nullptr); } glClear(GL_COLOR_BUFFER_BIT); glEnable(GL_TEXTURE_2D); glBindTexture(GL_TEXTURE_2D,tex); glTexSubImage2D(GL_TEXTURE_2D,0,0,0,W,H,GL_RGB,GL_UNSIGNED_BYTE,asciiMode ? asciiPixels.data() : pixels.data()); glColor3f(1,1,1); glBegin(GL_QUADS); glTexCoord2f(0,0); glVertex2f(-1,-1); glTexCoord2f(1,0); glVertex2f(1,-1); glTexCoord2f(1,1); glVertex2f(1,1); glTexCoord2f(0,1); glVertex2f(-1,1); glEnd(); glDisable(GL_TEXTURE_2D); drawControls(); glutSwapBuffers(); }
        void reshape(int w, int h) { winW=w; winH=h; glViewport(0,0,w,h); glutPostRedisplay(); }
void saveImage() { std::ofstream out("blackhole.ppm", std::ios::binary); out << "P6\n" << W << " " << H << "\n255\n"; for (int y=H-1; y>=0; --y) out.write(reinterpret_cast<const char*>(pixels.data()+y*W*3), W*3); std::cout << "Saved blackhole.ppm\n"; }
void refresh() { render(); glutPostRedisplay(); }
void tick(int) { static int last=glutGet(GLUT_ELAPSED_TIME), start=last, n=0; int now=glutGet(GLUT_ELAPSED_TIME); double dt=std::clamp((now-last)*0.001,0.0,0.25); last=now; if (animating) { simTime+=11.0*dt; refresh(); ++n; } now=glutGet(GLUT_ELAPSED_TIME); if (now-start>=3000) { std::cerr << "FPS: " << 1000.0*n/(now-start) << '\n'; start=now; n=0; } glutTimerFunc(1,tick,0); }
void key(unsigned char k, int, int) { if (k==' ') { animating = !animating; return; } if (k==27 || k=='q') std::exit(0); if (k=='s') { saveImage(); return; } if (k=='+' || k=='=') radius=std::max(25.0,radius-3); else if (k=='-') radius=std::min(75.0,radius+3); else if (k=='a') azimuth-=0.15; else if (k=='d') azimuth+=0.15; else if (k=='w') elevation=std::min(1.2,elevation+0.1); else if (k=='x') elevation=std::max(-1.2,elevation-0.1); else return; refresh(); }
void setQuality(int x) { asciiQuality=std::clamp((x-(winW-100))/78.0,0.0,1.0); glutPostRedisplay(); }
void motion(int x,int y) { if(sliderDrag) { setQuality(x); return; } if(orbiting) { azimuth+=(x-dragX)*0.01; elevation=std::clamp(elevation+(y-dragY)*0.01,-1.2,1.2); dragX=x; dragY=y; refresh(); } }
void mouse(int button,int state,int x,int y) {
if(button!=GLUT_LEFT_BUTTON) return;
if(state==GLUT_DOWN) {
if(x>=winW-110 && x<=winW-10 && y>=10 && y<=38) { asciiMode=!asciiMode; glutPostRedisplay(); return; }
if(asciiMode && x>=winW-110 && x<=winW-12 && y>=44 && y<=82) { sliderDrag=true; setQuality(x); return; }
orbiting=true; dragX=x; dragY=y;
} else if(state==GLUT_UP) {
if(sliderDrag) { sliderDrag=false; return; }
if(orbiting) { orbiting=false; azimuth+=(x-dragX)*0.01; elevation=std::clamp(elevation+(y-dragY)*0.01,-1.2,1.2); refresh(); }
}
}
int main(int argc, char** argv) { glutInit(&argc,argv); glutInitDisplayMode(GLUT_DOUBLE|GLUT_RGB); glutInitWindowSize(winW,winH); glutCreateWindow("Black hole - drag to orbit, +/- zoom, S save"); GLint swapInterval=0; CGLSetParameter(CGLGetCurrentContext(), kCGLCPSwapInterval, &swapInterval); glutDisplayFunc(display); glutReshapeFunc(reshape); glutKeyboardFunc(key); glutMouseFunc(mouse); glutMotionFunc(motion); glPixelStorei(GL_UNPACK_ALIGNMENT,1); render(); glutTimerFunc(60, tick, 0); glutMainLoop(); return 0; }
