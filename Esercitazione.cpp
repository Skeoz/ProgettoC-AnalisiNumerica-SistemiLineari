#include <iostream>
#include <iomanip>
#include <cmath>
#include <limits>

// ======================
//  Esercitazione CN
//  Andrea 5415544
//  Versione commentata
// ======================

using namespace std;

// Taylor exp via Horner
long double taylor_exp(long double x, int N)
{
    long double sum = 1.0L;
    for (int n = N; n > 0; --n)
        sum = 1.0L + x * sum / n;
    return sum;
}

// Machine epsilon template
template<typename T>
T machine_epsilon()
{
    T eps = T(1);
    while (T(1) + eps / T(2) > T(1))
        eps /= T(2);
    return eps;
}

int main()
{
    cout << setprecision(17);

    // Esercizio 1 somme associate
    const double b = 5e20, c = -5e20;
    cout << "Esercizio 1  Somme associate\n";
    cout << " i      (a+b)+c            a+(b+c)\n";
    for (int i = 0; i <= 6; ++i) {
        double a = 5 * pow(10.0, i);
        double res1 = (a + b) + c;
        double res2 = a + (b + c);
        cout << setw(2) << i << "  "
             << setw(18) << res1 << "  "
             << setw(18) << res2 << "\n";
    }

    // Esercizio 2 Taylor exp
    const double xs[] = { 0.5, 30.0, -0.5, -30.0 };
    const int Ns[]   = { 3, 10, 50, 100, 150 };
    cout << "\nEsercizio 2  Taylor exp";
    for (double x : xs) {
        cout << "\n\nx = " << x;
        for (int N : Ns) {
            long double approx;
            if (x >= 0) {
                approx = taylor_exp(x, N);
                cout << "\n  N=" << setw(3) << N
                     << "  approx=" << approx
                     << "  err_rel="
                     << fabs((approx - exp(x)) / exp(x));
            } else {
                long double direct = taylor_exp(x, N);
                long double reciprocal = 1.0L / taylor_exp(-x, N);
                cout << "\n  N=" << setw(3) << N
                     << "  direct=" << direct
                     << "  reciprocal=" << reciprocal;
            }
        }
    }

    // Esercizio 3  epsilon di macchina
    cout << "\n\nEsercizio 3  Epsilon di macchina";
    cout << "\n  float  eps = " << machine_epsilon<float>();
    cout << "\n  double eps = " << machine_epsilon<double>() << "\n";

    return 0;
}

