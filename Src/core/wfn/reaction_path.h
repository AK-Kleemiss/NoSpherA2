#pragma once
#include <filesystem>
#include <iosfwd>
#include <map>
#include <string>
#include <dusk/input.hpp>
#include <dusk/path.hpp>
#include <dusk/scan.hpp>

//-occ task = "path", "saddle", "ts", "explore" and "scan": DUSK's searches for reaction paths and transition states and its relaxed
//scan (dusk/path.hpp, dusk/scan.hpp) with the SCF of the toml. The [scf] keys have the names of dusk_cli.
struct reaction_task
{
	std::string task;
	std::filesystem::path end, start; //the other structure, the frames of the first path
	std::string external;             //command line of a program whose forces the search uses (dusk/external.hpp); before rough
	bool rough = true;                //a functional is searched on a coarse grid, what is shown refined with the toml's settings
	dusk::PathOptions path;
	dusk::Exploration explore;        //ways: also of saddle and ts
	dusk::RelaxedScanOptions scan;
};

bool is_reaction_task(const std::string& task);
//Takes the keys of `task` out of `keys`; those of another task stay there and are refused with the unknown ones
reaction_task read_reaction_task(std::map<std::string, std::string>& keys, const std::string& task, const std::filesystem::path& toml, std::ostream& log);
//Writes <stem>.path.json or <stem>.scan.json and the files beside it, a line per energy to `progress` and the tables to `log`.
//Returns the structure the wavefunction is for: the highest transition state of the best route, else the lowest one found; the last point of a scan
dusk::Molecule run_reaction_task(const reaction_task& t, const dusk::Input& in, const dusk::EnergyGradientFunction& add, const std::string& basis, const std::filesystem::path& stem, std::ostream& progress, std::ostream& log);
