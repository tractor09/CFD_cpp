#include <iostream>
#include <Eigen/Dense>
#include <armadillo>
#include <raylib.h>


using namespace std;

void heat_equation(const Eigen::MatrixXd& field_old,Eigen::MatrixXd& field_new,const Eigen::MatrixXd& field_curr,
double alpha,double dt, double dx, double dy) {
    int nx = field_curr.rows();
    int ny = field_curr.cols();
    for ( int i = 1; i < nx - 1; i++){
        for ( int j = 1; j < ny - 1;j++){
            field_new(i,j) = 2*field_curr(i,j) - field_old(i,j)
            + (alpha*alpha)*dt / (dx*dx) * (field_curr(i+1,j) - 2*(field_curr(i,j) + field_curr(i-1,j)))
            + (alpha*alpha)*dt/ (dy*dy) * (field_curr(i,j+1) - 2*(field_curr(i,j) + field_curr(i,j-1)));
        }
    }

    field_new.row(0) = field_old.row(0);
    field_new.row(nx-1) = field_old.row(nx-1);
    field_new.col(0) = field_old.col(0);
    field_new.col(ny-1) = field_old.col(ny-1);
}


int main() {
    InitWindow(800,800,"CFD viz");
    SetTargetFPS(1);
    const int nx = 50,ny = 50;
    Eigen::MatrixXd T_old = Eigen::MatrixXd::Zero(nx,ny);
    Eigen::MatrixXd T_new = Eigen::MatrixXd::Zero(nx,ny);
    Eigen::MatrixXd T_curr = Eigen::MatrixXd::Zero(nx,ny);
    

    T_curr(nx-2,ny-2) = 10;
    //T_old(1,1) = 100;
    float alpha = 0.5;
    float dt = 0.0001;
    float dx = 0.05;
    float dy = 0.05;

    while(!WindowShouldClose()) {
        BeginDrawing();
        ClearBackground(RAYWHITE);
        for(int i = 0; i < 10; i++) {
            heat_equation(T_old,T_new,T_curr,alpha,dt,dx,dy);
            T_old = T_curr;
            T_curr = T_new;
            for (int i = 0; i < nx; i++){
                for (int j = 0; j < ny; j++){
                    float val = T_new(i,j);
                    Color c = (val > 0) ? RED : BLUE;
                    DrawRectangle(10 + i*10,10 + j*10,8,8,c);
                }
            }
        }
        EndDrawing();
    }
    CloseWindow();
    return 0;
}