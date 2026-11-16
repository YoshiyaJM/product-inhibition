// extract_Ac_thresholds.cpp
//
// Extract operational UPPER error boundaries mu_c(L) defined by
//
//      A(mu_c, L) = A_c
//
// for A_c = 0.05, 0.10, 0.25, 0.50.
//
// This is intended for output from the current kpr-pi Newton solver, whose
// first numerical columns are:
//
//      mu  A  X_L_tot ...
//
// IMPORTANT:
// A(mu) is generally non-monotonic because of the anti-error threshold.
// Therefore this program does NOT take the first A=A_c crossing.
// It finds mu* = argmax_mu A and then searches only on the HIGH-mu side
// (mu >= mu*) for the upper crossing.
//
// Linear interpolation is used between adjacent sampled mu points.
//
// Build:
//   g++ extract_Ac_thresholds.cpp -O3 -std=c++17 -o extract_Ac_thresholds
//
// Usage:
//   ./extract_Ac_thresholds DATAFILE L [forward|backward|all]
//
// Example:
//   ./extract_Ac_thresholds kp-pi_kr_100_xp_0.9_L9 9 forward
//
// Output:
//   L  mu_star  A_max  mu_A0.05  mu_A0.10  mu_A0.25  mu_A0.50
//
// The parser understands comment markers such as
//   # BEGIN FORWARD
//   # BEGIN BACKWARD
// used by the current continuation solver.
//
// If the file has no branch markers, all numerical lines are used.
//
// If a requested crossing is not present in the sampled mu range, "nan"
// is printed.  In that case, extend the Delta/mu scan.
//

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

struct Point {
    double mu;
    double A;
};

static bool finite_point(const Point& p) {
    return std::isfinite(p.mu) && std::isfinite(p.A);
}

static std::vector<Point> read_points(const std::string& filename,
                                      const std::string& wanted_branch)
{
    std::ifstream in(filename);
    if (!in) {
        throw std::runtime_error("cannot open file: " + filename);
    }

    std::vector<Point> pts;
    std::string line;

    bool saw_branch_marker = false;
    std::string current_branch = "all";

    while (std::getline(in, line)) {
        if (line.empty())
            continue;

        if (line[0] == '#') {
            if (line.find("BEGIN FORWARD") != std::string::npos) {
                saw_branch_marker = true;
                current_branch = "forward";
            } else if (line.find("BEGIN BACKWARD") != std::string::npos) {
                saw_branch_marker = true;
                current_branch = "backward";
            }
            continue;
        }

        // If branch markers exist, keep only the requested branch.
        if (saw_branch_marker && wanted_branch != "all"
            && current_branch != wanted_branch)
            continue;

        std::istringstream iss(line);
        double mu, A;
        if (!(iss >> mu >> A))
            continue;

        Point p{mu, A};
        if (finite_point(p))
            pts.push_back(p);
    }

    if (pts.empty()) {
        throw std::runtime_error("no usable numerical (mu,A) rows found");
    }

    // Sort in increasing mu.
    std::sort(pts.begin(), pts.end(),
              [](const Point& a, const Point& b) {
                  return a.mu < b.mu;
              });

    // Collapse duplicate mu values by averaging A.
    // Usually there should be no duplicates within one continuation branch,
    // but this makes the postprocessor robust.
    std::vector<Point> clean;
    const double mu_tol = 1e-13;

    for (std::size_t i = 0; i < pts.size();) {
        std::size_t j = i + 1;
        double Asum = pts[i].A;
        int n = 1;

        while (j < pts.size()
               && std::fabs(pts[j].mu - pts[i].mu)
                  <= mu_tol * std::max(1.0, std::fabs(pts[i].mu))) {
            Asum += pts[j].A;
            ++n;
            ++j;
        }

        clean.push_back({pts[i].mu, Asum / n});
        i = j;
    }

    return clean;
}

// Find the UPPER A=A_c crossing:
// search from the maximum of A toward larger mu.
//
// Returns NaN if A_max < A_c or if the high-mu crossing is outside
// the sampled range.
static double upper_crossing(const std::vector<Point>& p,
                             std::size_t imax,
                             double Ac)
{
    const double NaN = std::numeric_limits<double>::quiet_NaN();

    if (p.empty() || imax >= p.size())
        return NaN;

    if (p[imax].A < Ac)
        return NaN;

    // Exact maximum on the requested level.
    if (std::fabs(p[imax].A - Ac) < 1e-14)
        return p[imax].mu;

    for (std::size_t i = imax; i + 1 < p.size(); ++i) {
        const double mu1 = p[i].mu;
        const double mu2 = p[i + 1].mu;
        const double A1  = p[i].A;
        const double A2  = p[i + 1].A;

        // We want the descending crossing on the high-mu side:
        // A1 >= Ac and A2 <= Ac.
        if (A1 >= Ac && A2 <= Ac) {
            if (std::fabs(A2 - A1) < 1e-15)
                return 0.5 * (mu1 + mu2);

            const double w = (Ac - A1) / (A2 - A1);
            return mu1 + w * (mu2 - mu1);
        }
    }

    return NaN;
}

int main(int argc, char* argv[])
{
    if (argc < 3 || argc > 4) {
        std::cerr
            << "Usage: " << argv[0]
            << " DATAFILE L [forward|backward|all]\n";
        return 1;
    }

    const std::string filename = argv[1];
    const int L = std::stoi(argv[2]);
    const std::string branch = (argc == 4) ? argv[3] : "forward";

    if (branch != "forward" && branch != "backward" && branch != "all") {
        std::cerr << "Error: branch must be forward, backward, or all\n";
        return 1;
    }

    try {
        const std::vector<Point> p = read_points(filename, branch);

        // Locate maximum A.
        std::size_t imax = 0;
        for (std::size_t i = 1; i < p.size(); ++i) {
            if (p[i].A > p[imax].A)
                imax = i;
        }

        const double mu_star = p[imax].mu;
        const double A_max   = p[imax].A;

        const double Ac_values[] = {0.05, 0.10, 0.25, 0.50};

        std::cout << std::setprecision(12);

        // Header goes to stderr so many L values can be concatenated cleanly.
        std::cerr
            << "# columns: L mu_star A_max"
            << " mu_A0.05 mu_A0.10 mu_A0.25 mu_A0.50\n";

        std::cout << L
                  << ' ' << mu_star
                  << ' ' << A_max;

        for (double Ac : Ac_values) {
            const double muc = upper_crossing(p, imax, Ac);
            std::cout << ' ' << muc;

            if (!std::isfinite(muc)) {
                std::cerr
                    << "# WARNING L=" << L
                    << " A_c=" << Ac
                    << ": upper crossing not found"
                    << " (A_max=" << A_max
                    << ", sampled mu=[" << p.front().mu
                    << "," << p.back().mu << "])\n";
            }
        }

        std::cout << '\n';
    }
    catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 2;
    }

    return 0;
}
