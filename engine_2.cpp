#include <iostream>
#include <Eigen/Dense>
#include <raylib.h>
#include <cmath>

using namespace std;

void wave_equation_3d(const std::vector<Eigen::MatrixXd>& field_old,
                      std::vector<Eigen::MatrixXd>& field_new,
                      const std::vector<Eigen::MatrixXd>& field_curr,
                      double alpha, double dt, double dx, double dy, double dz) {
    int nx = field_curr[0].rows();
    int ny = field_curr[0].cols();
    int nz = field_curr.size();
    
    cout << "Computing wave equation: nx=" << nx << " ny=" << ny << " nz=" << nz << endl;
    
    double c2_dt2_dx2 = (alpha*alpha)*(dt*dt) / (dx*dx);
    double c2_dt2_dy2 = (alpha*alpha)*(dt*dt) / (dy*dy);
    double c2_dt2_dz2 = (alpha*alpha)*(dt*dt) / (dz*dz);
    
    cout << "Coefficients: " << c2_dt2_dx2 << " " << c2_dt2_dy2 << " " << c2_dt2_dz2 << endl;
    
    for (int i = 1; i < nx - 1; i++){
        for (int j = 1; j < ny - 1; j++){
            for (int k = 1; k < nz - 1; k++){
                double val_curr = field_curr[k](i,j);
                double val_old = field_old[k](i,j);
                
                double laplacian_x = field_curr[k](i+1,j) - 2*field_curr[k](i,j) + field_curr[k](i-1,j);
                double laplacian_y = field_curr[k](i,j+1) - 2*field_curr[k](i,j) + field_curr[k](i,j-1);
                double laplacian_z = field_curr[k+1](i,j) - 2*field_curr[k](i,j) + field_curr[k-1](i,j);
                
                double laplacian = c2_dt2_dx2 * laplacian_x + 
                                  c2_dt2_dy2 * laplacian_y + 
                                  c2_dt2_dz2 * laplacian_z;
                
                field_new[k](i,j) = 2*val_curr - val_old + laplacian;
                
                // Check for bad values
                if (std::isnan(field_new[k](i,j))) {
                    cout << "NaN at [" << k << "](" << i << "," << j << ")" << endl;
                    field_new[k](i,j) = 0;
                }
                if (std::isinf(field_new[k](i,j))) {
                    cout << "Inf at [" << k << "](" << i << "," << j << ")" << endl;
                    field_new[k](i,j) = 0;
                }
                if (abs(field_new[k](i,j)) > 1e6) {
                    cout << "Large value " << field_new[k](i,j) << " at [" << k << "](" << i << "," << j << ")" << endl;
                    field_new[k](i,j) = (field_new[k](i,j) > 0) ? 1e6 : -1e6;
                }
            }
        }
    }
    
    cout << "Setting boundaries..." << endl;
    
    // Boundaries
    for (int k = 0; k < nz; k++) {
        field_new[k].row(0).setZero();
        field_new[k].row(nx-1).setZero();
        field_new[k].col(0).setZero();
        field_new[k].col(ny-1).setZero();
    }
    field_new[0].setZero();
    field_new[nz-1].setZero();
    
    cout << "Wave equation done" << endl;
}

int main() {
    cout << "Starting program..." << endl;
    
    InitWindow(800, 600, "CFD 3D Wave");
    cout << "Window initialized" << endl;
    
    Camera3D camera;
    camera.position = {3.0f, 3.0f, 3.0f};
    camera.target = {0.6f, 0.6f, 0.6f};
    camera.up = {0.0f, 1.0f, 0.0f};
    camera.fovy = 45.0f;
    camera.projection = CAMERA_PERSPECTIVE;
    
    SetTargetFPS(120);
    
    const int nx = 10, ny = 10, nz = 10;
    cout << "Creating matrices " << nx << "x" << ny << "x" << nz << endl;
    
    std::vector<Eigen::MatrixXd> u3d_new(nz, Eigen::MatrixXd::Zero(nx, ny));
    cout << "u3d_new created" << endl;
    
    std::vector<Eigen::MatrixXd> u3d_old(nz, Eigen::MatrixXd::Zero(nx, ny));
    cout << "u3d_old created" << endl;
    
    std::vector<Eigen::MatrixXd> u3d_curr(nz, Eigen::MatrixXd::Zero(nx, ny));
    cout << "u3d_curr created" << endl;

    // Initial pulse
    u3d_curr[nz/2](nx/2, ny/2) = 10.0;
    cout << "Initial condition set: u3d_curr[" << nz/2 << "](" << nx/2 << "," << ny/2 << ") = 10" << endl;
    
    float alpha = 1.0;
    float dx = 0.2;
    float dy = 0.2;
    float dz = 0.2;
    float dt = 0.5 * (dx / alpha) / sqrt(3.0);
    
    cout << "Parameters: alpha=" << alpha << " dt=" << dt << " dx=" << dx << endl;
    cout << "CFL = " << (alpha * dt / dx) * sqrt(3.0) << endl;
    
    int frame_count = 0;

    while(!WindowShouldClose()) {
        cout << "\n=== Frame " << frame_count++ << " ===" << endl;
        
        UpdateCamera(&camera, CAMERA_ORBITAL);
        
        // Simulation step
        cout << "Starting simulation iterations..." << endl;
        for(int iter = 0; iter < 1; iter++) {
            cout << "  Iteration " << iter << endl;
            wave_equation_3d(u3d_old, u3d_new, u3d_curr, alpha, dt, dx, dy, dz);
            cout << "  Copying data..." << endl;
            u3d_old = u3d_curr;
            u3d_curr = u3d_new;
            cout << "  Iteration " << iter << " done" << endl;
        }
        
        cout << "Starting rendering..." << endl;
        BeginDrawing();
        ClearBackground(RAYWHITE);
        BeginMode3D(camera);
        DrawGrid(10, 0.2f);
        
        cout << "Drawing cubes..." << endl;
        int cubes_drawn = 0;
        
        // Draw cubes
        for (int i = 0; i < nx; i++){
            for (int j = 0; j < ny; j++){
                for (int k = 0; k < nz; k++){
                    float val = u3d_new[k](i, j);
                    
                    if (abs(val) > 0.1) {
                        cubes_drawn++;
                        float intensity = std::min(abs(val) / 10.0f, 1.0f);
                        Color c = (val > 0) ? ColorAlpha(RED, intensity) : ColorAlpha(BLUE, intensity);
                        DrawCube({i*0.2f, j*0.2f, k*0.2f}, 0.18f, 0.18f, 0.18f, c);
                    }
                }
            }
        }
        
        cout << "Drew " << cubes_drawn << " cubes" << endl;
        
        EndMode3D();
        DrawFPS(10, 10);
        EndDrawing();
        
        cout << "Frame complete" << endl;
    }
    
    cout << "Closing window..." << endl;
    CloseWindow();
    cout << "Program finished" << endl;
    return 0;
}
