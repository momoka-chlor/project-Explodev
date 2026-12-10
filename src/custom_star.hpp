#pragma once
#include "physics.hpp"
#include <string>
#include <array>
#include <optional>
#include <map>
namespace star {
inline constexpr std::array<const char*,NISO> isotope_names={"h1","he3","he4","c12","n14","o16","ne20","mg24","si28","fe56"};
struct CustomStar {
    double mass=0, rotation=0;
    Mix fractions{}; // X_i, not molar abundance Y_i
    bool approximate=false;
    double metallicity() const;
    Mix molar() const;
};
// Validates all fields, including the table-domain opt-in.
void validate_custom_star(const CustomStar& s);
CustomStar parse_custom_star(const std::string& command);
std::string custom_star_help();
std::string describe_custom_star(const CustomStar& s);
struct Config;
struct ConsoleSettings {std::optional<CustomStar> star; std::map<std::string,double> values;};
ConsoleSettings parse_console(const std::string& script, ConsoleSettings initial = {});
// Compact, round-trip-safe executable settings; no command history.
std::string serialize_console(const ConsoleSettings& settings);
void apply_console(Config& config,const ConsoleSettings& settings,bool resume);
std::string console_help();
std::string describe_console(const ConsoleSettings& settings);

}
