#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>   // max, swap
#include <stdexcept>   // runtime\_error

// ============================================================
// Sistemi lineari - Andrea Peri 5415544 
// ============================================================
// - Costruisce 4 matrici di test
// - Risolve Ax = b con Gauss + pivoting parziale
// - Mostra l'effetto di una perturbazione del termine noto
// ============================================================

using namespace std;
using Mat = vector<vector<float>>;
using Vec = vector<float>;

// ------------------ Utilità ---------------------------------
static Vec matVecMul(const Mat& A, const Vec& x) {
int n = static_cast<int>(x.size());
Vec y(n, 0.f);
for (int i = 0; i < n; ++i)
for (int j = 0; j < n; ++j)
y[i] += A[i][j] * x[j];
return y;
}

static float normInf(const Vec& v) {
float m = 0.f;
for (float e : v) m = max(m, fabsf(e));
return m;
}

static Vec makeOnes(int n) { return Vec(n, 1.f); }

// ------------- Eliminazione di gauss ----------------------------
static Vec gaussSolve(Mat A, Vec b, bool pivot = true) {
int n = static_cast<int>(b.size());

// Forward elimination
for (int k = 0; k < n - 1; ++k) {
    if (pivot) {
        int imax = k;
        for (int i = k + 1; i < n; ++i)
            if (fabsf(A[i][k]) > fabsf(A[imax][k])) imax = i;
        if (imax != k) {
            swap(A[k], A[imax]);
            swap(b[k], b[imax]);
        }
    }
    float piv = A[k][k];
    if (fabsf(piv) < 1e-30f)
        throw runtime_error("Pivot nullo: sistema singolare");

    for (int i = k + 1; i < n; ++i) {
        float m = A[i][k] / piv;
        A[i][k] = 0.f;
        for (int j = k + 1; j < n; ++j) A[i][j] -= m * A[k][j];
        b[i] -= m * b[k];
    }
}

// Back substitution
Vec x(n);
for (int i = n - 1; i >= 0; --i) {
    float s = b[i];
    for (int j = i + 1; j < n; ++j) s -= A[i][j] * x[j];
    x[i] = s / A[i][i];
}
return x;

}

// ---------------- Matrici ---------------------------
static Mat buildA1() {
return {
{3, 1, -1, 0},
{0, 7, -3, 0},
{0, -3, 9, -2},
{0, 0, 4, -10}
};
}

static Mat buildA2() {
return {
{2, 4, -2, 0},
{1, 3, 0, 1},
{3, -1, 1, 2},
{0, -1, 2, 1}
};
}

static Mat buildPascal(int n) {
Mat P(n, Vec(n));
for (int i = 0; i < n; ++i)
for (int j = 0; j < n; ++j) {
long long c = 1;
int a = i + j, b = i;
for (int k = 1; k <= b; ++k) c = c * (a - k + 1) / k;
P[i][j] = static_cast<float>(c);
}
return P;
}

static Mat buildTridiag(int n) {
Mat T(n, Vec(n, 0.f));
for (int i = 0; i < n; ++i) {
T[i][i] = 2.f;
if (i > 0)     T[i][i - 1] = -1.f;
if (i < n - 1) T[i][i + 1] = -1.f;
}
return T;
}

// ---------------- Experiment runner ------------------------
static void run(const string& name, const Mat& A_original) {
int n = static_cast<int>(A_original.size());
Vec xbar = makeOnes(n);

// Primo test: soluzione ideale
Mat A = A_original;           // copia, gaussSolve la modifica
Vec b = matVecMul(A, xbar);
Vec x = gaussSolve(A, b);
float err = normInf(x) - 1.f; // xbar = 1
cout << left << setw(10) << name << " err_inf=" << fabsf(err) << '\n';

// Secondo test: perturbazione di b (1%)
Vec b2 = b;
float nb = normInf(b);
for (int i = 0; i < n; ++i) b2[i] += nb * ((i % 2 == 0) ? -0.01f : 0.01f);

Vec xtil = gaussSolve(A_original, b2);
float diff = 0.f;
for (int i = 0; i < n; ++i) diff = max(diff, fabsf(xtil[i] - x[i]));
cout << "             pert diff=" << diff << "\n\n";

}

int main() {
cout << fixed << setprecision(6);

run("A1",  buildA1());
run("A2",  buildA2());
run("P10", buildPascal(10));
run("T54", buildTridiag(54));

return 0;

}


