#pragma once
#include <cmath>

//Coefficient of x^(l-ey-ez) y^ey z^ez in r^l Y_lm, the real harmonics unit-normalised on the sphere without the
//Condon-Shortley phase (libcint's convention): Helgaker, Joergensen, Olsen eq. 6.4.47 times sqrt((2l+1)/4pi)
inline double nos_test_solid_harmonic(const int l, const int m, const int ey, const int ez)
{
	const int am = std::abs(m);
	if (l - am - ez < 0 || (l - am - ez) % 2) return 0.0;
	auto binom = [](const int n, const int k) { double b = 1.0; for (int i = 1; i <= k; i++) b = b * (n - k + i) / i; return k < 0 || k > n ? 0.0 : b; };
	auto fact = [](const int n) { double f = 1.0; for (int i = 2; i <= n; i++) f *= i; return f; };
	const int t = (l - am - ez) / 2;
	double s = 0.0;
	for (int v2 = m < 0; v2 <= am; v2 += 2)
	{
		if (ey < v2 || (ey - v2) % 2 || (ey - v2) / 2 > t) continue;
		s += ((t + (v2 - (m < 0)) / 2) % 2 ? -1.0 : 1.0) * std::pow(0.25, t) * binom(l, t) * binom(l - t, am + t) * binom(t, (ey - v2) / 2) * binom(am, v2);
	}
	return s * std::sqrt(2.0 * fact(l + am) * fact(l - am) / (m == 0 ? 2.0 : 1.0)) / (std::pow(2.0, am) * fact(l)) * std::sqrt((2.0 * l + 1.0) / (4.0 * 3.14159265358979323846));
}
