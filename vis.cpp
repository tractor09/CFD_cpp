#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include "matplotlib-cpp/matplotlibcpp.h"
namespace plt = matplotlibcpp;

int main(){

    std:: ifstream file("/Users/traviscarlson/code/Projects_w_Claire/PDE_PINN/history/option_call/AAPL.csv");
    std::string line;

    if (!file.is_open()) {
        std::cerr << "Could not open file\n";
        return 1;
    }

    
    std::vector<double> true_vals, pred_vals;

    std::getline(file,line);


    while(std::getline(file,line)) {
        std::stringstream ss(line);
        std::string item;

        double true_val, pred_val;

        std::getline(ss,item, ',');
        true_val = std::stod(item);

        std::getline(ss, item, ',');
        pred_val = std::stod(item);

        true_vals.push_back(true_val);
        pred_vals.push_back(pred_val);
        
    }
    
    file.close();

    plt::figure();
    plt::scatter(true_vals,pred_vals);
    plt::xlabel("True Option Price");
    plt::ylabel("Predicted Option Price");
    plt::title("AAPL: True vs Pred");
    plt::show();
    return 0;

}

