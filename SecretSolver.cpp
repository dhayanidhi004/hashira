#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <nlohmann/json.hpp>

using json = nlohmann::json;

long long baseToDecimal(const std::string& value, int base) {
    long long res = 0;
    for (char c : value) {
        int digit = 0;
        if ('0' <= c && c <= '9') digit = c - '0';
        else if ('a' <= c && c <= 'f') digit = c - 'a' + 10;
        else if ('A' <= c && c <= 'F') digit = c - 'A' + 10;
        res = res * base + digit;
    }
    return res;
}

std::vector<double> gaussianElimination(std::vector<std::vector<double>> A, std::vector<double> b) {
    int n = b.size();
    for (int i = 0; i < n; ++i) {
        int pivot = i;
        for (int r = i + 1; r < n; ++r)
            if (fabs(A[r][i]) > fabs(A[pivot][i]))
                pivot = r;
        std::swap(A[i], A[pivot]);
        std::swap(b[i], b[pivot]);
        for (int r = i+1; r < n; ++r) {
            double factor = A[r][i] / A[i][i];
            for (int c = i; c < n; ++c) A[r][c] -= factor * A[i][c];
            b[r] -= factor * b[i];
        }
    }
    std::vector<double> x(n);
    for (int i = n-1; i >= 0; --i) {
        double sum = 0;
        for (int c = i+1; c < n; ++c) sum += A[i][c] * x[c];
        x[i] = (b[i]-sum)/A[i][i];
    }
    return x;
}

std::vector<double> findPolynomialCoefficients(const std::vector<double>& x, const std::vector<double>& y, int k) {
    int n = k;
    std::vector<std::vector<double>> A(n, std::vector<double>(n));
    std::vector<double> b(n);
    for (int i = 0; i < n; ++i) {
        b[i] = y[i];
        for (int j = 0; j < n; ++j) {
            A[i][j] = pow(x[i], n - j - 1);
        }
    }
    return gaussianElimination(A, b);
}

int main() {
    std::ifstream inputFile("testcase.json");
    if (!inputFile.is_open()) {
        std::cerr << "Can't open input JSON file.\n";
        return 1;
    }

    json j;
    inputFile >> j;

    int n = j["keys"]["n"];
    int k = j["keys"]["k"];

    std::vector<std::pair<double,double>> roots;
    for (auto& el : j.items()) {
        if (el.key() == "keys") continue;
        int x = std::stoi(el.key());
        int base = std::stoi(el.value()["base"].get<std::string>());
        std::string val = el.value()["value"];
        long long y_dec = baseToDecimal(val, base);
        roots.emplace_back((double)x, (double)y_dec);
    }

    std::sort(roots.begin(), roots.end(), [](auto& a, auto& b){ return a.first < b.first; });

    std::cout << "Decoded roots (x, y):" << std::endl;
    for (auto& p : roots)
        std::cout << "(" << p.first << ", " << p.second << ")\n";

    if (k > n) {
        std::cerr << "Not enough roots to solve polynomial." << std::endl;
        return 1;
    }

    std::vector<double> x_vals, y_vals;
    for (int i = 0; i < k; ++i) {
        x_vals.push_back(roots[i].first);
        y_vals.push_back(roots[i].second);
    }

    std::vector<double> coeffs = findPolynomialCoefficients(x_vals, y_vals, k);
    std::cout << "\nPolynomial Coefficients (degree " << k-1 << "):\n";
    for (size_t i = 0; i < coeffs.size(); ++i)
        std::cout << coeffs[i] << (i == coeffs.size() - 1 ? "\n" : " ");
    return 0;
}
