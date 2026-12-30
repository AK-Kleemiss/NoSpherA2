#include "pch.h"
#include "wfn_class.h"
#include "convenience.h"
#include "mo_class.h"
#include "cube.h"
#include "constants.h"
#include "fchk.h"
#include "basis_set.h"
#include "nos_math.h"
#include "gto_integrals.h"
#include "integrator.h"
#include "cell.h"

long long int WFN::pre[9][5][5][9] = {};
long long int WFN::Afac_pre[9][5][9] = {};
constexpr void WFN::fill_pre()
{
	for (int j = 0; j < 9; j++)
		for (int l = 0; l < 5; l++)
			for (int m = 0; m < 5; m++)
			{
				int imax = std::min(j, l);
				int imin = std::max(0, j - m);
				for (int i = imin; i <= imax; i++)
					pre[j][l][m][i] = constants::ft[j] * constants::ft[l] / constants::ft[l - i] / constants::ft[i] * constants::ft[m] / constants::ft[m - j + i] / constants::ft[j - i];
			}
}

constexpr void WFN::fill_Afac_pre()
{
	for (int l = 0; l < 9; l++)
		for (int r = 0; r <= l / 2; r++)
			for (int s = 0; s <= (l - 2 * r) / 2; s++)
				Afac_pre[l][r][s] = constants::ft[r] * constants::ft[s] * constants::ft[l - 2 * r - 2 * s];
}

void WFN::reset()
{
	ncen = 0;
	nfunc = 0;
	nmo = 0;
	nex = 0;
	charge = 0;
	ECP_m = 0;
	multi = 0;
	origin = e_origin::NOT_YET_DEFINED;
	total_energy = 0.0;
	virial_ratio = 0.0;
	basis_set_name = " ";
	comment = "Test";
	path.clear();
	method.clear();
	MOs.clear();
	natural_rotation.clear();
	coef_primitive_major.clear();
	coef_primitive_major_valid = false;
	prim_exp_group.clear();
	group_exponent.clear();
	center_group_start.clear();
	center_min_exponent.clear();
	prim_ao.clear();
	prim_ao_scale.clear();
	coef_ao_major.clear();
	centers.clear();
	types.clear();
	exponents.clear();
	UT_DensityMatrix.clear();
	UT_SpinDensityMatrix.clear();
	DM = dMatrix2();
	DM_beta = dMatrix2();
	MO_sph = dMatrix2();
	basis_set = NULL;
	cub.clear();
	atoms.clear();
	fitted.clear();
	modified = false;
	d_f_switch = false;
	distance_switch = false;
	has_ECPs = false;
	isBohr = false;
	is_unrestricted = false;
};

WFN::WFN()
{
	reset();
	fill_pre();
	fill_Afac_pre();
};

WFN::WFN(e_origin given_origin)
{
	reset();
	origin = given_origin;
	fill_pre();
	fill_Afac_pre();
};

WFN::WFN(const std::filesystem::path &filename, const bool &debug)
{
	reset();
	fill_pre();
	fill_Afac_pre();
	read_known_wavefunction_format(filename, std::cout, debug);
};

WFN::WFN(const std::filesystem::path &filename, const int g_charge, const int g_mult, const bool &debug) {
	reset();
	charge = g_charge;
	multi = g_mult;
	fill_pre();
	fill_Afac_pre();
	read_known_wavefunction_format(filename, std::cout, debug);
};

bool WFN::push_back_atom(const std::string &label, const double &x, const double &y, const double &z, const int &_charge, const atomID &ID)
{
	ncen++;
	if (_charge >= 1)
		atoms.emplace_back(label, ID, ncen, x, y, z, _charge);
	else
	{
		atoms.emplace_back();
		return false;
	}
	return true;
};

bool WFN::push_back_atom(const atom &given)
{
	ncen++;
	atoms.push_back(given);
	return true;
};

bool WFN::erase_atom(const int &nr)
{
	err_checkf(nr < ncen, "unreasonable atom number", std::cout);
	// By index: removeElement matches by value, and the value it is given
	// is a reference into the vector std::remove then shifts under it.
	atoms.erase(atoms.begin() + nr);
	ncen--;
	return true;
};

bool WFN::push_back_MO(const int &nr, const double &occ, const double &ener)
{
	nmo++;
	err_checkf(nr <= nmo, "unreasonable MO number", std::cout);
	MOs.push_back(MO(nr, occ, ener));
	invalidate_coef_cache();
	return true;
};

bool WFN::push_back_MO(const int &nr, const double &occ, const double &ener, const int &oper)
{
	nmo++;
	MOs.push_back(MO(nr, occ, ener, oper));
	invalidate_coef_cache();
	return true;
};

bool WFN::push_back_MO(const MO &given)
{
	nmo++;
	MOs.push_back(given);
	invalidate_coef_cache();
	return true;
};

void WFN::push_back_MO_coef(const int &nr, const double &value)
{
	err_checkf(nr < nmo, "not enough MOs", std::cout);
	MOs[nr].push_back_coef(value);
	invalidate_coef_cache();
};

void WFN::assign_MO_coefs(const int &nr, vec &values)
{
	err_checkf(nr < nmo, "not enough MOs", std::cout);
	MOs[nr].assign_coefs(values);
	invalidate_coef_cache();
};

const double &WFN::get_MO_energy(const int &mo) const
{
	err_checkf(mo < nmo, "not enough MOs", std::cout);
	return MOs[mo].get_energy();
}

const void WFN::clear_MOs()
{
	MOs.clear();
	MOs.shrink_to_fit();
	nmo = 0;
	invalidate_coef_cache();
}

bool WFN::push_back_center(const int &cent)
{
	if (cent <= ncen && cent > 0)
		centers.push_back(cent);
	else
		return false;
	return true;
};

bool WFN::erase_center(const int &g_nr)
{
	centers.erase(centers.begin() + g_nr - 1);
	return true;
};

const std::string WFN::get_centers(const bool &bohr) const
{
	std::string temp;
	for (int i = 0; i < ncen; i++)
	{
		temp.append(atoms[i].get_label());
		temp.append(" ");
		if (bohr)
			temp.append(std::to_string(get_atom_coordinate(i, 0)));
		else
			temp.append(std::to_string(constants::bohr2ang(get_atom_coordinate(i, 0))));
		temp.append(" ");
		if (bohr)
			temp.append(std::to_string(get_atom_coordinate(i, 1)));
		else
			temp.append(std::to_string(constants::bohr2ang(get_atom_coordinate(i, 1))));
		temp.append(" ");
		if (bohr)
			temp.append(std::to_string(get_atom_coordinate(i, 2)));
		else
			temp.append(std::to_string(constants::bohr2ang(get_atom_coordinate(i, 2))));
		temp.append("\n");
	}
	return temp;
};

const void WFN::list_centers() const
{
	for (int i = 0; i < ncen; i++)
	{
		std::cout << atoms[i].get_nr() << " " << atoms[i].get_label() << " "
			<< get_atom_coordinate(i, 0) << " " << get_atom_coordinate(i, 1) << " "
			<< get_atom_coordinate(i, 2) << " " << get_atom_charge(i) << "\n";
	}
};

const MO &WFN::get_MO(const int &n) const
{
	if (n < nmo)
		return MOs[n];
	else
	{
		err_not_impl_f("Wrong MO number", std::cout);
		return MOs[0];
	}
}
const int WFN::get_MO_op_count(const int &op) const
{
	int count = 0;
#pragma omp parallel for reduction(+ : count)
	for (int i = 0; i < nmo; i++)
		if (MOs[i].get_op() == op)
			count++;
	return count;
};

void WFN::delete_MO(const int &nr)
{
	err_checkf(nr < nmo, "not enough MOs", std::cout);
	MOs.erase(MOs.begin() + nr);
	nmo--;
	invalidate_coef_cache();
};

bool WFN::push_back_type(const int &type)
{
	types.push_back(type);
	return true;
};

bool WFN::erase_type(const int &nr)
{
	err_checkf(nr >= 1, "Wrong type to erase!", std::cout);
	types.erase(types.begin() + nr - 1);
	return true;
};

bool WFN::push_back_exponent(const double &e)
{
	exponents.push_back(e);
	return true;
};

bool WFN::erase_exponent(const int &nr)
{
	if (nr < 1)
		return false;
	exponents.erase(exponents.begin() + (nr - 1));
	return true;
};

bool WFN::remove_primitive(const int &nr)
{
	nex--;
	invalidate_coef_cache();
	if (erase_center(nr) && erase_exponent(nr) && erase_type(nr))
	{
		for (int n = 0; n < nmo; n++)
			MOs[n].erase_coef(nr, nex);
		return true;
	}
	else
		return false;
};

bool WFN::add_primitive(const int &cent, const int &type, const double &e, double *values)
{
	if (!push_back_center(cent) || !push_back_type(type) || !push_back_exponent(e))
		return false;
	nex++;
	invalidate_coef_cache();
	for (int n = 0; n < nmo; n++)
		MOs[n].push_back_coef(values[n]);
	return true;
};

void WFN::change_type(const int &nr)
{
	err_checkf(nr < nex, "Wrong input", std::cout);
	bool end = false;
	while (!end)
	{
		std::cout << "Please enter the new type you want to assign: ";
		int new_type = 0;
		std::cin >> new_type;
		if (new_type > ncen || new_type < 0)
		{
			std::cout << "Sorry, wrong input, try again!\n";
			continue;
		}
		types[nr - 1] = new_type;
		end = true;
		set_modified();
	}
};

void WFN::change_exponent(const int &nr)
{
	err_checkf(nr < nex, "Wrong input", std::cout);
	bool end = false;
	while (!end)
	{
		std::cout << "Please enter the new exponent you want to assign: ";
		int new_exp = 0;
		std::cin >> new_exp;
		if (new_exp > ncen || new_exp < 0)
		{
			std::cout << "Sorry, wrong input, try again!\n";
			continue;
		}
		exponents[nr - 1] = new_exp;
		invalidate_coef_cache();
		end = true;
		set_modified();
	}
};

void WFN::change_center(const int &nr)
{
	bool end = false;
	while (!end)
	{
		std::cout << "Please enter the new center you want to assign: ";
		int new_center = 0;
		std::cin >> new_center;
		if (new_center > ncen || new_center < 0)
		{
			std::cout << "Sorry, wrong input, try again!\n";
			continue;
		}
		centers[nr - 1] = new_center;
		invalidate_coef_cache();
		end = true;
		set_modified();
	}
};

bool WFN::set_MO_coef(const int &nr_mo, const int &nr_primitive, const double &value)
{
	err_checkf(nr_mo < MOs.size(), "MO doesn't exist!", std::cout);
	invalidate_coef_cache();
	return MOs[nr_mo].set_coefficient(nr_primitive, value);
};

const void WFN::list_primitives() const
{
	for (int i = 0; i < nex; i++)
	{
		std::cout << i << " center: " << centers[i] << " type: " << types[i] << " exponent: " << exponents[i] << "\n";
	}
};

bool WFN::remove_center(const int &nr)
{
	if (nr < 1 || nr > ncen)
		return false;
	// nr is the 1-based centre: drop its primitives (backwards, remove_primitive is 1-based),
	// then the atom, and renumber the centres behind it
	for (int i = nex - 1; i >= 0; i--)
		if (centers[i] == nr && !remove_primitive(i + 1))
			return false;
	erase_atom(nr - 1);
	for (int i = 0; i < nex; i++)
		if (centers[i] > nr)
			centers[i]--;
	set_modified();
	return true;
}

bool WFN::add_exp(const int &cent, const int &type, const double &e)
{
	if (!push_back_center(cent) || !push_back_type(type) || !push_back_exponent(e))
		return false;
	nex++;
	return true;
};

const double &WFN::get_MO_coef(const int &nr_mo, const int &nr_primitive) const
{
	err_checkf(nr_mo < MOs.size() && nr_mo >= 0, "WRONG INPUT!", std::cout);
	return MOs[nr_mo].get_coefficient(nr_primitive);
};

const double &WFN::get_MO_coef_f(const int &nr_mo, const int &nr_primitive) const
{
	err_checkf(nr_mo < MOs.size() && nr_mo >= 0, "WRONG INPUT!", std::cout);
	return MOs[nr_mo].get_coefficient_f(nr_primitive);
};

const double *WFN::get_MO_coef_ptr(const int &nr_mo)
{
	err_checkf(nr_mo < MOs.size() && nr_mo >= 0, "WRONG INPUT!", std::cout);
	return MOs[nr_mo].get_coefficient_ptr();
};

const int WFN::get_MO_primitive_count(const int &nr_mo) const
{
	err_checkf(nr_mo < MOs.size() && nr_mo >= 0, "WRONG INPUT!", std::cout);
	return MOs[nr_mo].get_primitive_count();
};

std::vector<asym_atom> WFN::extract_xyz(const std::string& unit) {
	std::vector<asym_atom> atoms;
	const d3 dummy_coords({0, 0, 0});
	for (int i = 0; i < ncen; i++) {
		atom temp_atom = get_atom(i);
		d3 temp_coords = temp_atom.get_pos();
		if (isBohr == true && unit == "angstrom") {
			temp_coords[0] = constants::bohr2ang(temp_coords[0]);
			temp_coords[1] = constants::bohr2ang(temp_coords[1]);
			temp_coords[2] = constants::bohr2ang(temp_coords[2]);
		}
		else if (isBohr == false && unit == "bohr") {
			temp_coords[0] = constants::ang2bohr(temp_coords[0]);
			temp_coords[1] = constants::ang2bohr(temp_coords[1]);
			temp_coords[2] = constants::ang2bohr(temp_coords[2]);
		}
		atoms.emplace_back(asym_atom(temp_atom.get_label(), temp_atom.get_charge(), temp_coords, dummy_coords, 1.0, 1.0, cdouble(0.0, 0.0)));
	}
	return atoms;
}
const double WFN::get_maximum_MO_coefficient(bool occu) const {
	double max_coef = 0.0;
	for (int i = 0; i < nmo; i++) {
		if (occu && MOs[i].get_occ() == 0.0)
			continue;
		for (int j = 0; j < nex; j++) {
			if (std::abs(MOs[i].get_coefficients()[j]) > max_coef) {
				max_coef = std::abs(MOs[i].get_coefficients()[j]);
			}
		}
	}
	return max_coef;
};

const double WFN::get_atom_coordinate(const unsigned int &nr, const unsigned int &axis) const
{
	err_checkf(!((int)nr >= ncen || axis > 2), "This input is invalid for get_atom_coordinate!", std::cout);
	return atoms[nr].get_coordinate(axis);
};

const d3 WFN::get_atom_pos(const unsigned int &nr) const
{
	err_checkf(!(nr >= ncen), "This input is invalid for get_atom_coordinate!", std::cout);
	return atoms[nr].get_pos();
};

void WFN::print_primitive(const int &nr) const
{
	std::cout << "center assignement: " << centers[nr] << " type: " << types[nr]
		<< " exponent: " << exponents[nr] << std::endl
		<< "MO coefficients:";
	for (int i = 0; i < nmo; i++)
	{
		std::cout << MOs[i].get_coefficient(nr) << "   ";
		if (i % 5 == 0)
			std::cout << "\n";
	}
};

const int WFN::get_nmo(const bool &only_occ) const
{
	if (!only_occ)
		return nmo;
	else
	{
		int count = 0;
#pragma omp parallel for reduction(+ : count)
		for (int i = 0; i < MOs.size(); i++)
		{
			if (MOs[i].get_occ() != 0.0)
			{
				count++;
			}
		}
		return count;
	}
};

const unsigned int WFN::get_nr_electrons() const
{
	unsigned int count = 0;
	for (int i = 0; i < ncen; i++)
		count += get_atom_charge(i);
	count -= charge;
	return count;
};

const unsigned int WFN::get_nr_ECP_electrons() const
{
	unsigned int count = 0;
	for (int i = 0; i < ncen; i++)
		count += atoms[i].get_ECP_electrons();
	return count;
}

double WFN::count_nr_electrons(void) const
{
	double count = 0;
	for (int i = 0; i < nmo; i++)
		count += MOs[i].get_occ();
	return count;
};

double WFN::count_alpha_electrons(void) const
{
	double count = 0;
	for (int i = 0; i < nmo; i++)
		if (MOs[i].get_spin() == 0)
			count += MOs[i].get_occ();
	return count;
}

double WFN::count_beta_electrons(void) const
{
	double count = 0;
	for (int i = 0; i < nmo; i++)
		if (MOs[i].get_spin() == 1)
			count += MOs[i].get_occ();
	return count;
}

const double WFN::get_atom_basis_set_exponent(const int &nr_atom, const int &nr_prim) const
{
	if (nr_atom < ncen && nr_atom >= 0 && (int)atoms[nr_atom].get_basis_set_size() > nr_prim && nr_prim >= 0)
		return atoms[nr_atom].get_basis_set_exponent(nr_prim);
	else
		return -1;
};

const double WFN::get_atom_basis_set_coefficient(const int &nr_atom, const int &nr_prim) const
{
	if (nr_atom < ncen && nr_atom >= 0 && (int)atoms[nr_atom].get_basis_set_size() > nr_prim && nr_prim >= 0)
		return atoms[nr_atom].get_basis_set_coefficient(nr_prim);
	else
		return -1;
};

bool WFN::change_atom_basis_set_exponent(const int &nr_atom, const int &nr_prim, const double &value)
{
	if (nr_atom < ncen && nr_atom >= 0 && (int)atoms[nr_atom].get_basis_set_size() > nr_prim && nr_prim >= 0)
	{
		atoms[nr_atom].set_basis_set_exponent(nr_prim, value);
		set_modified();
		return true;
	}
	else
		return false;
};

bool WFN::change_atom_basis_set_coefficient(const int &nr_atom, const int &nr_prim, const double &value)
{
	err_checkf(nr_atom < ncen && nr_atom >= 0 && (int)atoms[nr_atom].get_basis_set_size() > nr_prim && nr_prim >= 0, "Wrong input!", std::cout);
	atoms[nr_atom].set_basis_set_coefficient(nr_prim, value);
	set_modified();
	return true;
};

const int WFN::get_atom_primitive_count(const int &nr) const
{
	if (nr < ncen && nr >= 0)
		return (int)atoms[nr].get_basis_set_size();
	else
		return -1;
};

const int WFN::get_basis_set_shell(const unsigned int &nr_atom, const unsigned int &nr_prim) const
{
	if ((int)nr_atom < ncen && atoms[nr_atom].get_basis_set_size() > (int)nr_prim)
	{
		return atoms[nr_atom].get_basis_set_shell(nr_prim);
	}
	else
		return -1;
};

const int WFN::get_atom_primitive_type(const int &nr_atom, const int &nr_prim) const
{
	if (nr_atom < atoms.size() && nr_atom >= 0 && nr_prim < (int)atoms[nr_atom].get_basis_set_size() && nr_prim >= 0)
		return atoms[nr_atom].get_basis_set_type(nr_prim);
	else
		return -1;
};

const int WFN::get_atom_shell_count(const unsigned int &nr) const
{
	if ((int)nr < ncen)
		return (int)atoms[nr].get_shellcount_size();
	else
		return -1;
};

const int WFN::get_atom_shell_primitives(const unsigned int &nr_atom, const unsigned int &nr_shell) const
{
	if ((int)nr_atom < ncen && (int)nr_shell < atoms[nr_atom].get_shellcount_size())
		return atoms[nr_atom].get_shellcount(nr_shell);
	else
		return -1;
};

const int WFN::get_shell_type(const unsigned int &nr_atom, const unsigned int &nr_shell) const
{
	if (static_cast<int>(nr_atom) < ncen && nr_shell < atoms[nr_atom].get_shellcount_size())
	{
		int primitive_counter = 0;
		while (atoms[nr_atom].get_basis_set_shell(primitive_counter) != nr_shell)
			primitive_counter++;
		return atoms[nr_atom].get_basis_set_type(primitive_counter);
	}
	else
		return -1;
};

const int WFN::get_shell_center(const unsigned int &nr_atom, const unsigned int &nr_shell) const
{
	if (static_cast<int>(nr_atom) < ncen && nr_shell < atoms[nr_atom].get_shellcount_size())
		return centers[get_shell_start_in_primitives(nr_atom, nr_shell)];
	else
		return -1;
};

const int WFN::get_shell_start(const unsigned int &nr_atom, const unsigned int &nr_shell) const
{
	if (static_cast<int>(nr_atom) < ncen && nr_shell < atoms[nr_atom].get_shellcount_size())
	{
		int primitive_counter = 0;
#pragma loop(no_vector)
		for (int s = 0; s < static_cast<int>(nr_shell); s++)
			primitive_counter += atoms[nr_atom].get_shellcount(s);
		return primitive_counter;
	}
	else
		return -1;
};

const int WFN::get_shell_start_in_primitives(const unsigned int &nr_atom, const unsigned int &nr_shell) const
{
	if (static_cast<int>(nr_atom) < ncen && nr_shell < atoms[nr_atom].get_shellcount_size())
	{
		//cartesian components of a shell: the gap between consecutive first_type blocks, 1, 3, 6, 10, 15, ...,
		//so g and above count too
		const auto cart_components = [](const int shell_type) {
			return (shell_type >= 1 && shell_type < static_cast<int>(std::size(constants::first_type)))
				? constants::first_type[shell_type] - constants::first_type[shell_type - 1]
				: 0;
		};
		int primitive_counter = 0;
		for (unsigned int a = 0; a < nr_atom; a++)
			for (unsigned int s = 0; s < atoms[a].get_shellcount_size(); s++)
				primitive_counter += cart_components(get_shell_type(a, s)) * atoms[a].get_shellcount(s);
		for (unsigned int s = 0; s < nr_shell; s++)
			primitive_counter += cart_components(get_shell_type(nr_atom, s)) * atoms[nr_atom].get_shellcount(s);
		return primitive_counter;
	}
	else
		return -1;
};

const int WFN::get_shell_end(const unsigned int &nr_atom, const unsigned int &nr_shell) const
{
	if (static_cast<int>(nr_atom) < ncen && nr_shell < atoms[nr_atom].get_shellcount_size())
	{
		if (nr_shell == atoms[nr_atom].get_shellcount_size() - 1)
			return (int)atoms[nr_atom].get_basis_set_size() - 1;
		int primitive_counter = 0;
		while (atoms[nr_atom].get_basis_set_shell(primitive_counter) != (nr_shell + 1))
			primitive_counter++;
		return primitive_counter - 1;
	}
	else
		return -1;
};

const std::string WFN::get_atom_label(const unsigned int &nr) const
{
	std::string error_return{ '?' };
	if (nr < static_cast<unsigned int>(ncen))
		return atoms[nr].get_label();
	else
		return error_return;
};

const int WFN::get_nr_basis_set_loaded() const
{
	int count = 0;
	for (int a = 0; a < ncen; a++)
		if (atoms[a].get_basis_set_loaded())
			count++;
	return count;
};

const bool WFN::get_atom_basis_set_loaded(const int &nr) const
{
	if (nr < ncen && nr >= 0)
		return atoms[nr].get_basis_set_loaded();
	else
	{
		std::cout << "invalid atom choice in atom_basis_set_loaded!" << std::endl;
		return false;
	}
};

const int WFN::get_atom_charge(const int &nr) const
{
	if (nr < ncen && nr >= 0)
		return atoms[nr].get_charge();
	else
	{
		std::cout << "invalid atom choice in atom_basis_set_loaded!" << std::endl;
		return -1;
	}
};

void WFN::push_back_DM(const double &value)
{
	UT_DensityMatrix.push_back(value);
};

void WFN::resize_DM(const int &size, const double &value)
{
	UT_DensityMatrix.resize(size, value);
};

const double WFN::get_DM(const int &nr) const
{
	if (nr >= 0 && nr < UT_DensityMatrix.size())
		return UT_DensityMatrix[nr];
	else
	{
		std::cout << "Requested nr out of range! Size: " << UT_DensityMatrix.size() << " nr: " << nr << std::endl;
		return -1;
	}
};

bool WFN::set_DM(const int &nr, const double &value)
{
	if (nr >= 0 && nr < UT_DensityMatrix.size())
	{
		UT_DensityMatrix[nr] = value;
		return true;
	}
	else
	{
		std::cout << "invalid arguments for set_DM! Input was: " << nr << ";" << value << std::endl;
		return false;
	}
};

void WFN::push_back_SDM(const double &value)
{
	UT_SpinDensityMatrix.push_back(value);
};

void WFN::resize_SDM(const int &size, const double &value)
{
	UT_SpinDensityMatrix.resize(size, value);
};

const double WFN::get_SDM(const int &nr) const
{
	if (nr >= 0 && nr < UT_SpinDensityMatrix.size())
		return UT_SpinDensityMatrix[nr];
	else
	{
		std::cout << "Requested nr out of range! Size: " << UT_SpinDensityMatrix.size() << " nr: " << nr << std::endl;
		return -1;
	}
};

bool WFN::set_SDM(const int &nr, const double &value)
{
	if (nr >= 0 && nr < UT_SpinDensityMatrix.size())
	{
		UT_SpinDensityMatrix[nr] = value;
		return true;
	}
	else
	{
		std::cout << "invalid arguments for set_SDM! Input was: " << nr << ";" << value << std::endl;
		return false;
	}
};

void WFN::set_has_ECPs(const bool &in, const bool &apply_to_atoms, const int &ECP_mode)
{
	has_ECPs = in;
	ECP_m = ECP_mode;
	if (!apply_to_atoms)
		return;
	//1 = def2, 2 = xTB, 3 = pTB; the bound-checked accessor keeps an atom heavier than the tables from
	//reading past their end
	auto core_of = [ECP_mode](const int Z)
		{
			switch (ECP_mode)
			{
			case 1: return constants::ECP_core_electrons(constants::ECP_electrons, Z);
			case 2: return constants::ECP_core_electrons(constants::ECP_electrons_xTB, Z);
			case 3: return constants::ECP_core_electrons(constants::ECP_electrons_pTB, Z);
			default: return 0;
			}
		};
	if (ECP_mode < 1 || ECP_mode > 3)
		return;
	//past the tables the accessor returns zero, correctly, but a silent zero on a run that asked for ECP
	//cores counts them as valence, so the heaviest such atom is named
	int heaviest_beyond_tables = 0;
	for (int i = 0; i < ncen; i++)
	{
		const int Z = get_atom_charge(i);
		if (Z > constants::heaviest_ECP_element)
			heaviest_beyond_tables = std::max(heaviest_beyond_tables, Z);
		//zero: the table declares no core, which is not a declaration of zero, so a count read from the file stays
		const int core = core_of(Z);
		if (core != 0)
			atoms[i].set_ECP_electrons(core);
	}
	if (heaviest_beyond_tables != 0)
		std::cout << "\nECP cores were asked for, but the tables stop at Z = "
		<< constants::heaviest_ECP_element << " and this structure contains Z = "
		<< heaviest_beyond_tables << ": those atoms are treated as all-electron, which is what "
		"their basis set has to be for the electron count to add up.\n";
};

void WFN::set_ECPs(ivec &nr, ivec &elcount)
{
	has_ECPs = true;
	err_checkf(nr.size() == elcount.size(), "mismatch in size of atoms and ECP electrons!", std::cout);
#pragma omp parallel for
	for (int i = 0; i < ncen; i++)
	{
		for (int j = 0; j < nr.size(); j++)
		{
			std::cout << "checking " << get_atom_charge(i) << " against " << nr[j] << "\n";
			if (get_atom_charge(i) == nr[j])
			{
				std::cout << "Adding " << elcount[j] << " electron to atom " << i << "with charge " << get_atom_charge(i) << "\n";
				atoms[i].set_ECP_electrons(elcount[j]);
				break;
			}
		}
	}
};

WFN::WFN(const WFN &right)
{
	reset();
	*this = right;
};

WFN &WFN::operator=(const WFN &right)
{
	if (this == &right)
		return *this;
	reset();
	ncen = right.ncen;
	nfunc = right.nfunc;
	nmo = right.nmo;
	nex = right.nex;
	charge = right.charge;
	ECP_m = right.ECP_m;
	multi = right.multi;
	origin = right.origin;
	total_energy = right.total_energy;
	virial_ratio = right.virial_ratio;
	basis_set_name = right.basis_set_name;
	comment = right.comment;
	path = right.path;
	method = right.method;
	MOs = right.MOs;
	centers = right.centers;
	types = right.types;
	exponents = right.exponents;
	UT_DensityMatrix = right.UT_DensityMatrix;
	UT_SpinDensityMatrix = right.UT_SpinDensityMatrix;
	DM = right.DM;
	DM_beta = right.DM_beta;
	MO_sph = right.MO_sph;
	basis_set = right.basis_set;
	cub = right.cub;
	fitted = right.fitted;
	atoms = right.atoms;
	modified = right.modified;
	d_f_switch = right.d_f_switch;
	distance_switch = right.distance_switch;
	has_ECPs = right.has_ECPs;
	isBohr = right.isBohr;
	is_unrestricted = right.is_unrestricted;
	natural_rotation = right.natural_rotation;
	fill_pre();
	fill_Afac_pre();
	return *this;
};

int WFN::calculate_charge()
{
	int atomic_charges = 0;
	double mo_charges = 0;
	for (int a = 0; a < ncen; a++)
	{
		int nr = get_atom_charge(a);
		if (nr == 0)
		{
			std::cout << "ERROR: Atomtype misunderstanding!\n";
			return -1000;
		}
		atomic_charges += nr - get_atom_ECP_electrons(a);
	}
	for (int mo = 0; mo < nmo; mo++)
	{
		mo_charges += get_MO_occ(mo);
	}
	return atomic_charges - (int)mo_charges;
};

int WFN::calculate_charge(std::ostream &file)
{
	int atomic_charges = 0;
	double mo_charges = 0;
	for (int a = 0; a < ncen; a++)
	{
		int nr = get_atom_charge(a);
		if (nr == 0)
		{
			file << "ERROR: Atomtype misunderstanding!\n";
			return -1000;
		}
		atomic_charges += nr - get_atom_ECP_electrons(a);
	}
	for (int mo = 0; mo < nmo; mo++)
	{
		mo_charges += get_MO_occ(mo);
	}
	return atomic_charges - (int)mo_charges;
};

bool WFN::guess_multiplicity(std::ostream &file)
{
	const auto electrons = get_nr_electrons() - get_nr_ECP_electrons(); //an ECP core can be odd
	if (electrons % 2 == 0)
	{
		file << "With " << electrons << " electrons your system appears to have multiplicity 1." << std::endl;
		assign_multi(1);
	}
	else if (electrons % 2 == 1)
	{
		file << "With " << electrons % 2 << " electron this seems to be open shell, assuming multiplicity 2." << std::endl;
		assign_multi(2);
	}
	else
	{
		file << "This is awkward... i dind't think of this case yet, contact Florian to implement it!" << std::endl;
		return false;
	}
	return true;
};

bool WFN::push_back_cube(const std::string &filepath, const bool &full, const bool &expert)
{
	cub.emplace_back(filepath, full, *this, std::cout, expert);
	return true;
};

void WFN::pop_back_cube()
{
	cub.pop_back();
}

const unsigned int WFN::get_atom_integer_mass(const unsigned int &atomnr) const
{
	if (get_atom_charge(atomnr) > 86)
	{
		std::cout << "Sorry, only implemented until Rn yet, ask Florian for increases!" << std::endl;
		return 0;
	}
	if (get_atom_charge(atomnr) <= 0)
	{
		std::cout << "sorry, something seems wrong with the atoms you requested!" << std::endl;
		return 0;
	}
	return constants::integer_masses[get_atom_charge(atomnr) - 1];
};

const double WFN::get_atom_real_mass(const int &atomnr) const
{
	if (get_atom_charge(atomnr) > 86)
	{
		std::cout << "Sorry, only implemented until Xe yet, ask Florian for increases!" << std::endl;
		return 0;
	}
	if (get_atom_charge(atomnr) <= 0)
	{
		std::cout << "sorry, something seems wrong with the atoms you requested!" << std::endl;
		return 0;
	}
	return constants::real_masses[get_atom_charge(atomnr) - 1];
}

const double &WFN::get_MO_occ(const int &nr) const
{
	return MOs[nr].get_occ();
};

const int &WFN::get_MO_op(const int &nr) const
{
	return MOs[nr].get_op();
};

void WFN::delete_unoccupied_MOs()
{
	for (int i = static_cast<int>(MOs.size()) - 1; i >= 0; i--)
	{
		if (get_MO_occ(i) == 0.0)
		{
			MOs.erase(MOs.begin() + i);
			nmo--;
		}
	}
	invalidate_coef_cache();
};
void WFN::delete_Qs() {
	for (int i = static_cast<int>(atoms.size()) - 1; i >= 0; i--) {
		if (atoms[i].get_charge() == 119) {
			atoms.erase(atoms.begin() + i);
			ncen--;
			// centres are 1-based, i is the 0-based atom index: only atoms behind the dummy shift
			for (int j = 0; j < centers.size(); j++)
				if (centers[j] > i + 1)
					centers[j]--;
		}
	}
}

void WFN::pop_back_MO()
{
	MOs.pop_back();
	nmo--;
	invalidate_coef_cache();
}

bool WFN::delete_basis_set()
{
	for (int a = 0; a < get_ncen(); a++)
	{
		atoms[a].clear_shellcount();
		int nr_prim = get_atom_primitive_count(a);
		for (int p = 0; p < nr_prim; p++)
		{
			bool succes = erase_atom_primitive(a, 0);
			if (!succes)
				return false;
		}
	}
	return true;
};

std::string WFN::get_atom_label(const int &nr) const
{
	return atoms[nr].get_label();
};

int WFN::get_atom_ECP_electrons(const int &nr) const
{
	return atoms[nr].get_ECP_electrons();
};

basis_set_entry WFN::get_atom_basis_set_entry(const int &nr, const int &bs) const
{
	return atoms[nr].get_basis_set_entry(bs);
};

bool WFN::erase_atom_primitive(const unsigned int &nr, const unsigned int &nr_prim)
{
	if ((int)nr < ncen && (int)nr_prim < atoms[nr].get_basis_set_size())
	{
		atoms[nr].erase_basis_set(nr_prim);
		return true;
	}
	else
		return false;
};

std::filesystem::path WFN::get_cube_path(const int &nr) const
{
	return cub[nr].get_path();
};

void WFN::write_cube_file(const int &nr, const std::filesystem::path &filename, const bool &debug) {
	err_checkf(nr < cub.size(), "Wrong cube selected!", std::cout);
	if (cub[nr].get_path() != filename) {
		cub[nr].set_path(filename);
	}
	if (debug) {
		std::cout << "Writing cube file to: " << filename << std::endl;
	}
	cub[nr].write_file(filename);
	if (debug) {
		std::cout << "Cube file written!" << std::endl;
	}
}
void WFN::write_cube_xdgraph(const int &nr, const std::filesystem::path &filename, const bool &debug) {
	err_checkf(nr < cub.size(), "Wrong cube selected!", std::cout);
	if (cub[nr].get_path() != filename) {
		cub[nr].set_path(filename);
	}
	if (debug) {
		std::cout << "Writing cube file to: " << filename << std::endl;
	}
	cub[nr].write_xdgraph(filename);
	if (debug) {
		std::cout << "Cube file written!" << std::endl;
	}
}

void WFN::calc_rho_cube(cube &cube_data) const
{
	_time_point start = get_time();
	const int s1 = cube_data.get_size(0), s2 = cube_data.get_size(1), s3 = cube_data.get_size(2), total_size = s1 * s2 * s3;
	;
	std::cout << "Lets go into the loop! There is " << total_size << " points" << std::endl;
	ProgressBar *progress = new ProgressBar(total_size, 50, "=", " ", "Calculating Rho");

	vec v1{
		cube_data.get_vector(0, 0),
		cube_data.get_vector(1, 0),
		cube_data.get_vector(2, 0) },
		v2{
			cube_data.get_vector(0, 1),
			cube_data.get_vector(1, 1),
			cube_data.get_vector(2, 1) },
			v3{
				cube_data.get_vector(0, 2),
				cube_data.get_vector(1, 2),
				cube_data.get_vector(2, 2) },
				orig{
					cube_data.get_origin(0),
					cube_data.get_origin(1),
					cube_data.get_origin(2) };

#pragma omp parallel
	{
		vec2 d;
		vec phi((*this).get_nmo(), 0.0);
		d.resize((*this).get_ncen());
		for (int i = 0; i < (*this).get_ncen(); i++)
			d[i].resize(16, 0.0);
#pragma omp for schedule(dynamic)
		for (int index = 0; index < total_size; index++)
		{
			int i = index / (s2 * s3);
			int j = (index / s3) % s2;
			int k = index % s3;

			vec PosGrid{
				i * v1[0] + j * v2[0] + k * v3[0] + orig[0],
				i * v1[1] + j * v2[1] + k * v3[1] + orig[1],
				i * v1[2] + j * v2[2] + k * v3[2] + orig[2] };

			cube_data.set_value(i, j, k, (*this).compute_dens(cube_data.get_pos(i, j, k), d, phi));
			progress->update();
		}
	}
	delete (progress);

	using namespace std;
	_time_point end = get_time();
	if (get_sec(start, end) < 60)
		std::cout << "Time to calculate Values: " << fixed << setprecision(0) << get_sec(start, end) << " s" << endl;
	else if (get_sec(start, end) < 3600)
		std::cout << "Time to calculate Values: " << fixed << setprecision(0) << get_sec(start, end) / 60 << " m " << get_sec(start, end) % 60 << " s" << endl;
	else
		std::cout << "Time to calculate Values: " << fixed << setprecision(0) << get_sec(start, end) / 3600 << " h " << (get_sec(start, end) % 3600) / 60 << " m" << endl;
	cube_data.calc_dv();
	std::cout << "Number of electrons: " << std::fixed << std::setprecision(4) << cube_data.sum() << std::endl;
};

void WFN::write_rho_cube(const double &radius, const double &increment) const {
	using namespace std;
	properties_options opts;
	opts.radius = radius;
	opts.resolution = increment;
	WFN dummy = (*this);
	readxyzMinMax_fromWFN(dummy, opts);
	cube CubeRho(opts.NbSteps, dummy.get_ncen(), true);
	dummy.delete_unoccupied_MOs();
	CubeRho.give_parent_wfn(dummy);
	std::cout << "Starting work..." << endl;

	for (int i = 0; i < 3; i++)
	{
		CubeRho.set_origin(i, opts.MinMax[i]);
		CubeRho.set_vector(i, i, (opts.MinMax[i + 3] - opts.MinMax[i]) / opts.NbSteps[i]);
	}
	CubeRho.set_comment1("Calculated density using NoSpherA2");
	CubeRho.set_comment2("from " + dummy.get_path().string());
	CubeRho.set_path((dummy.get_path().parent_path() / dummy.get_path().stem()).string() + "_rho.cube");

	calc_rho_cube(CubeRho);

	std::filesystem::path fn((dummy.get_path().parent_path() / dummy.get_path().stem()).string() + "_rho.cube");
	CubeRho.write_file(fn, false);
};
