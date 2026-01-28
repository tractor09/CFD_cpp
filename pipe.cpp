#include <iostream>
#include <Eigen/Dense>
#include <armadillo>
#include <raylib.h>
#include <cmath>

using namespace std;

/// 3D pipe fluid flow


// 304 stainless steel pipe
struct Pipe{
    float mass_new; // kg
    float mass_old = 1.0f; // kg
    const float density = 8000.0f; // kgm^3
    const float cp = 500.0f; // J/(kg-K)
    const float k = 16.0f; // W / (m-K)
    const float h_bar = 15.0f; // W/m^2 * K
    float vol;
    float alpha = k / (density * cp);
    const float rho = 0.5f; // m (inside radius)
    const float drho = 0.001f; // m 
    const float rho_out = 0.6f; // m (outside radius)
    const float dphi = 60.0f; 
    const float dz = 1.0f;
    const float length = 10.0f; // m
    const float angle = dphi*(PI/180.0f);
    const int nz = length/dz;
    const int nphi = 360/dphi; // rotational differential length
    const int nrho = (rho_out-rho)/drho; // radial length differential
    const float dt = 1e-5;//.001*(dz*dz);
    std::vector<float> temp_old;
    std::vector<float> temp_new;
    std::vector<float> out_new;
    std::vector<float> out_old;
    float temp_curr = 0.0f;
    const float hot_temp = 973;
    const float A_s = 2.0f*PI*rho*dz; // m^2 (inside surface area)
    const float A_out = 2.0f*PI*rho_out*dz; // m^2 (outside surface area)
    const float A = PI*rho*rho; // m^2 (perpendicular area)
    const float dV = 2.0f*PI*rho*drho*dz; // m^3 (differential volume slice)
    const float T_min = 100.0f; // kelvin
    const float emiss = 0.1; // unitless emmissivity constant
    const float temp_out = 60.0f;
    const float dv_out = 2.0f*PI*rho_out*drho*dz;
    Pipe() : 
      temp_old(nz, T_min),
      temp_new(nz, T_min),
      out_new(nz,temp_out),
      out_old(nz,temp_out) {}
};

struct Global{
    const float temp = 10.0f;
    const float sigma = 5.67e-8f; // W / m^2 * K^4
};

// h2o molecules
struct Particle{
    Vector3 pos;
    Vector3 vel;
    const float mass = 0.01f; // kg
    const float r = 0.03f; // m (radius)
    const float A = 4*PI*(r*r); // m^2 (surface area)


};

// water
struct Fluid2{
    const float mew = 0.0015;
    float temp_curr = 0.0f;
    const float temp_max = 160.0f; // kelvin
    float total_area = 0.0f;
    const float length = 10;
    const float dz = 1.0f; 
    const int nz = length / dz;
    std::vector<float> Ftemp_old; // vector for old fluid temp
    std::vector<float> Ftemp_new; // vector for new fluid temp
    Color c = {0,0,0,0};
    
    const float density = 1000.0f; // kg/m^3
    float vel = 1.0f; //m/s
    float mag = 0.0f; // avg magnitude of velocity
    float m_dot = 0.0f;; // avg mass transfer 
    float mass = 10.0f; // g
    const float cp = 4180.0f; // J / (kg - K)
    float h_bar = 125.0f; // W / m^2 * K
    const float k = 0.6f; // W/m * K
    Fluid2() :
        Ftemp_new(nz,0.0f),
        Ftemp_old(nz,temp_max) {}
};

// oil
struct Fluid{
    const float mew = 0.05;
    float temp_curr = 0.0f;
    const float temp_max = 250.0f; // kelvin
    float total_area = 0.0f;
    const float length = 10.0f;
    const float dz = 1.0f; 
    const int nz = length / dz;
    std::vector<float> Ftemp_old; // vector for old fluid temp
    std::vector<float> Ftemp_new; // vector for new fluid temp
    Color c = {0,0,0,0};
    
    const float density = 850.0f; // kg/m^3
    float vel = 1.0f; //m/s
    float mag = 0.0f; // avg magnitude of velocity
    float m_dot = 0.0f;; // avg mass transfer 
    float mass = 10.0f; // g
    const float cp = 1800.0f; // J / (kg - K)
    float h_bar = 40.0f; // W / m^2 * K
    const float k = 0.12f; // W/m * K
    Fluid() :
        Ftemp_new(nz,0.0f),
        Ftemp_old(nz,temp_max) {}
};

void FluidInfo(const std::vector<Particle>& particles,Pipe& pipe, Fluid& fluid){
    
    for (const Particle& p : particles){
        fluid.mass += p.mass;
        fluid.mag += sqrt((p.vel.x*p.vel.x) + (p.vel.y*p.vel.y) + (p.vel.z*p.vel.z));
        
    }
    fluid.mag /= particles.size();
    fluid.m_dot = fluid.density*fluid.mag*pipe.A; 
    //fluid.m_dot = fluid.m_dot / pipe.nz;
    //fluid.mag = fluid.mag / pipe.nz;
    
}

template <typename A, typename B>
float Convection(const A& obj1, const B& obj2, const float obj1temp, const float obj2temp,const float area) {
    float convection = obj1.h_bar*area*(obj1temp - obj2temp); // heat transfer
    return convection;
}
template <typename C, typename D>
float Conduction(const C& obj1, const D& obj2, const float obj1temp, const float obj2temp,const float area1) {
    float conduction = -obj1.k*area1*(obj1temp - obj2temp)/obj1.drho;
    return conduction;
}
template <typename E, typename F>
float Radiation (const E& obj1, const F& obj2, const float obj1temp, const float obj2temp,const float area){
    float radiation = obj1.sigma*obj2.emiss*area*(std::pow(obj1temp,4) - std::pow(obj2temp,4));
    return radiation;
}


void pipe_step(const std::vector<Eigen::MatrixXd>& u_old,std::vector<Eigen::MatrixXd>& u_new,Pipe& pipe,Fluid& fluid,const std::vector<Particle>& particles, Global global){

    fluid.mag = 0.0f;
    fluid.mass = 0.0f;
    fluid.m_dot = 0.0f;
    float conduction = 0.0f;

    float avg_temp = 0.0f;
    FluidInfo(particles, pipe,fluid);


    for (int i = 1; i < pipe.nz-1; i++){
        int loc_in = 0;

        pipe.temp_curr = u_old[i](loc_in,pipe.nphi-1);
        fluid.temp_curr = fluid.Ftemp_old[i];
        
        float area1 = pipe.angle*pipe.rho*pipe.dz;
        
        
        float convection_in = Convection(pipe,fluid,fluid.Ftemp_old[i],u_old[i](loc_in,pipe.nphi-1),area1);
        fluid.Ftemp_new[i] = fluid.Ftemp_old[i] - pipe.dt*(fluid.m_dot*fluid.cp*(fluid.Ftemp_old[i] - fluid.Ftemp_old[i-1])/pipe.dz)/(fluid.density*pipe.A) + pipe.dt*convection_in/(fluid.density*pipe.A_s*pipe.dz*fluid.cp); // updating new temp for the fluid
        convection_in = convection_in/pipe.nphi;
        
        for (int k = 0; k < pipe.nphi-1;k++){
            u_new[i](loc_in,k) = u_old[i](loc_in,k) + pipe.dt*convection_in/(pipe.density * pipe.cp * pipe.dV);
            
            for (int j = loc_in+1; j < pipe.nrho-1;j++) {
                float rho = pipe.rho + j*pipe.drho;
                float dV = 2.0f * PI * rho * pipe.dz;
                area1 = pipe.angle*rho*pipe.dz;
                float conduction_in = Conduction(pipe,fluid,u_old[i](j,k),u_old[i](j+1,k),area1);
                
                u_new[i](j+1,k) = u_old[i](j,k) + pipe.dt*(conduction_in)/(pipe.density*pipe.cp*dV);

            }
            area1 = pipe.angle*pipe.rho_out*pipe.dz;
            conduction = Conduction(pipe,fluid,u_old[i](pipe.nrho-2,k),u_old[i](pipe.nrho-1,k),area1);
            float radiation = Radiation(global,pipe,u_old[i](pipe.nrho-1,k),global.temp,area1);
            float convection_out = Convection(pipe,global,u_old[i](pipe.nrho-1,k),global.temp,area1);
            u_new[i](pipe.nrho-1,k) = u_old[i](pipe.nrho-1,k) + pipe.dt*(conduction - radiation - convection_out)/(pipe.density*pipe.cp*pipe.dv_out);
            
        }
        for (int j = 1; j < pipe.nrho-1;j++){
            for (int k = 1;k < pipe.nphi-1;k++){
                
                float r = ((j-1) * pipe.drho) + pipe.rho;
                
                float drdudr = (1.0/r)*(u_old[i](j+1,k) - u_old[i](j-1,k))/(2.0*pipe.drho) + (u_old[i](j+1,k) - 2*u_old[i](j,k) + u_old[i](j-1,k))/(pipe.drho*pipe.drho);
                float dudphi = (1.0/(r*r*pipe.angle*pipe.angle))*(u_old[i](j,k+1) - 2*u_old[i](j,k) + u_old[i](j,k-1));
                float dudz = (u_old[i+1](j,k) - 2*u_old[i](j,k) + u_old[i-1](j,k))/(pipe.dz*pipe.dz);
                u_new[i](j,k) = u_old[i](j,k) + pipe.dt*pipe.alpha*(drdudr + dudphi + dudz);
            }
        }
    }
}


void DrawPipe(std::vector<Eigen::MatrixXd>& u3d_new,Pipe pipe, Fluid fluid,Global global){
    float val = 0.0f;
    for (int i = 0; i < pipe.nz; i++){
        
        int loc_in = 0;

        int loc_out = pipe.nrho - 1;
        int loc_mid = (pipe.nrho) / 2;

        float fac_in = fabs(u3d_new[i](loc_in,pipe.nphi/2) - global.temp) / pipe.hot_temp;//(fluid.temp_max - global.temp);
        float fac_mid = fabs(u3d_new[i](loc_mid,pipe.nphi/2) - global.temp) / pipe.hot_temp;//(fluid.temp_max - global.temp);
        float fac_out = fabs(u3d_new[i](loc_out,pipe.nphi/2) - global.temp) / pipe.hot_temp;//(fluid.temp_max - global.temp);
        
        fac_in = clamp(fac_in,0.0f,1.0f);
        fac_mid = clamp(fac_mid,0.0f,1.0f);
        fac_out = clamp(fac_out,0.0f,1.0f);
        //cout << "fac_in = " << fac_in << endl;
        //cout << "fac = " << fac_mid << endl;
        //cout << "fac_out = " << fac_out << endl;
        
        
        Color c = Fade(ColorLerp(BLUE,RED,fac_in),0.6f);
        Color c_mid = Fade(ColorLerp(BLUE,RED,fac_mid),0.5f);
        Color cl = Fade(ColorLerp(BLUE,RED,fac_out),0.4f);


        float mid = pipe.rho_out - (pipe.rho_out - pipe.rho)/2;
        Vector3 startpos = {i * pipe.dz,0.0f,0.0f};
        Vector3 endpos = {(i+1) * pipe.dz, 0.0f,0.0f};
        Color transparent = Fade(RAYWHITE,0.5f);

        DrawCylinderEx(startpos,endpos, pipe.rho, pipe.rho,pipe.nz,c);
        DrawCylinderEx(startpos,endpos, mid, mid, pipe.nz,c_mid);
        DrawCylinderEx(startpos,endpos, pipe.rho_out, pipe.rho_out,pipe.nz,cl);
        //DrawCylinderWiresEx(startpos,endpos, pipe.rho_out, pipe.rho_out,pipe.nz,BLACK);
       
        
    }
}

void Particle_step(std::vector<Particle>& particles, Pipe& pipe,Fluid& fluid){
    float avg = fluid.mag / particles.size();
    float Re = fluid.density*avg*pipe.rho/fluid.mew;
    //cout << Re << endl;
    float Nu = 0.0f;
    if (Re < 2300) {
        Nu = 3.66;
    }
    else{
        Nu = 0.023*std::pow(Re,0.8);
    }
    fluid.h_bar = Nu*fluid.k/(2*pipe.rho);
    

    for (auto& p : particles) {

        p.pos.x += p.vel.x * 500.0f*pipe.dt;
        if (p.pos.x > pipe.length){
            p.pos.x = 0.0f;

        }
        if (p.pos.y > pipe.rho_out){
            p.vel.y = -p.vel.y;
        }
        if (p.pos.z > pipe.rho_out){
            p.vel.z = -p.vel.z;
        }
    }
}

int main() {
    InitWindow(800, 600, "CFD 3D Wave");
    Camera3D camera;
    camera.position = {5.0f, 2.0f, 4.0f};
    camera.target = {5.0f, 0.0f, 0.0f};
    camera.up = {0.0f, 1.0f, 0.0f};
    camera.fovy = 90.0f;
    camera.projection = CAMERA_PERSPECTIVE;
    
    SetTargetFPS(120);
    Pipe pipe;
    Fluid fluid;
    Global global;
    std::vector<Eigen::MatrixXd> u3d_new(pipe.nz, Eigen::MatrixXd::Zero(pipe.nrho, pipe.nphi));
    cout << "u3d_new created" << endl;
    
    std::vector<Eigen::MatrixXd> u3d_old(pipe.nz, Eigen::MatrixXd::Zero(pipe.nrho, pipe.nphi));
    cout << "u3d_old created" << endl;
    for (int i = 0; i < pipe.nz; i++){
        for (int j = 0; j < pipe.nrho; j++){
            for (int k = 0; k < pipe.nphi; k++){
                u3d_old[i](j,k) = pipe.T_min;
            }
        }
    }

    std::vector<Particle> particles;
    const int num_particles = 400;
    for (int n = 0; n < num_particles; n++) {
        float r = pipe.rho * sqrt(GetRandomValue(0,800)/1000.0f);
        float theta = 2*PI*GetRandomValue(0,1000)/1000.0f;

        Particle p;
        float randn = GetRandomValue(600,800)/1000.0f;
        p.pos = {
            randn,
            r * cos(theta),
            r * sin(theta)
        };    
        float x_vel = 1.5*randn;
        float y_vel = 1.0*randn;
        float z_vel = 1.0*randn;
        p.vel = {x_vel,y_vel,z_vel};
        particles.push_back(p);
    }
    fluid.Ftemp_old[0] = fluid.temp_max; // add sinusoidal input or exponential possibly.
    // for loop for heat on pipe
    //for (int i = 0;i < pipe.nrho;i++){
        //for (int k = 0;k < pipe.nphi;k++){
            //cout << "in here the initial conidtion" << u3d_old[1](i,k) << endl;
            //float r = i * pipe.drho*0.005;
            //u3d_old[0](i,k) = exp(-0.2f * r*r);
            //u3d_old[0](i,k) = 10*i;
        //}
    //}

    int frame_count = 0;

    cout << "Starting simulation iterations..." << endl;
    while(!WindowShouldClose()) {

        //UpdateCamera(&camera,CAMERA_ORBITAL);
        for(int iter = 0; iter < 2; iter++) {
            
            pipe_step(u3d_old, u3d_new, pipe, fluid, particles,global);
            
            std::swap(u3d_old,u3d_new);
            std::swap(pipe.temp_old,pipe.temp_new);
            std::swap(fluid.Ftemp_old,fluid.Ftemp_new);
            std::swap(pipe.out_old,pipe.out_new);
            Particle_step(particles,pipe,fluid);

            //for (int i = 0; i < pipe.nz; i++){
                //for (int k = 0; k < pipe.nphi; k++){
                    //u3d_new[i](pipe.nrho-1,k) = pipe.temp_new[i];
                //}
            //}
            
            for (int j = 0; j < pipe.nrho;j++){
                for (int k = 0;k < pipe.nphi; k++){
                    u3d_new[0](j,k) = u3d_new[1](j,k);
                    u3d_new[pipe.nz-1](j,k) = u3d_new[pipe.nz-2](j,k);
                    
                }
            }
        }
        
        BeginDrawing();
        ClearBackground(GRAY);
        BeginMode3D(camera);
        DrawGrid(30,0.2f);
        float fac = 0.0f;
        for (int i = 0; i < pipe.nz;i++){
            fac += fluid.Ftemp_new[i];
            
            
       }
       fac /= pipe.nz;
       fluid.c = Fade(ColorLerp(BLUE,RED,fac),1.0f);
        
        for (auto& p : particles){
           
                
            DrawSphere(p.pos, p.r, fluid.c);
            
        }   
        DrawPipe(u3d_new,pipe,fluid,global);
        
        EndMode3D();
        int loc_in = 0;

        int loc_out = pipe.nrho - 1;
        int loc_mid = (pipe.nrho) / 2;
        int iz = pipe.nz/2;
        DrawText(TextFormat("Mid Pipe Temp = %3f", u3d_new[iz](loc_mid,pipe.nphi/2)),300,70,20,BLACK);
        DrawText(TextFormat("Outside Pipe Temp = %3f", u3d_new[iz](loc_out,pipe.nphi/2)),300,90,20,BLACK);
        DrawText(TextFormat("Inside Pipe Temp = %3f", u3d_new[iz](loc_in,pipe.nphi/2)),300,50,20,BLACK);
        DrawText(TextFormat("Fluid Temp = %3f", fluid.Ftemp_new[iz]),300,30,20,BLACK);
        
        DrawFPS(10,10);
        EndDrawing();
    }
    CloseWindow();
    return 0;
}