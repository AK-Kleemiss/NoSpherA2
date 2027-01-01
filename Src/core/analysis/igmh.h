#pragma once
#include "convenience.h"
#include <filesystem>
#include <iosfwd>

class WFN;
struct properties_options;

//Independent gradient model on the Hirshfeld partition (IGMH), Lu and Chen, J. Comput. Chem. 43 (2022) 539. The gradient of atom i is
//g_i = w_i grad rho - rho grad w_i (the erratum's form, ChemRxiv 2022-g1m34; sum g_i = grad rho), and delta g = sum |g_i| - |sum g_i|
//is large where the gradients of two atoms or fragments cancel

//delta G of every pair of atoms a in A (rows) and b in B, the integral of |g_a| + |g_b| - |g_a + g_b|, and of the two fragments
vec2 igmh_pairs(const WFN &wavy, const ivec &A, const ivec &B, double &inter, int accuracy = 3);
//fragments: one or two lists of 0-based atoms, a missing B being all other atoms. Writes <stem>_IGMH_inter.cube and <stem>_IGMH_signed_rho.cube
void igmh_report(const WFN &wavy, ivec2 fragments, const properties_options &grid, const std::filesystem::path &stem, std::ostream &out);
