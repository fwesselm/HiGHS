/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HPRESOLVE_CLIQUE_TABLE_H_
#define HPRESOLVE_CLIQUE_TABLE_H_

#include <vector>

#include "mip/HighsCliqueTable.h"

class HPresolveCliqueTable {
  HighsCliqueTable* table = nullptr;

  struct ColState {
    enum Value : int8_t { kActive, kFixedZero, kFixedOne, kEliminated };
    Value value;

    ColState() : value(kActive) {}
    ColState(Value v) : value(v) {}

    bool isActive() const { return value == kActive; }
    bool isEliminated() const { return value == kEliminated; }
    bool isFixed() const { return value == kFixedOne || value == kFixedZero; }
    bool isFixedTo(bool val) const {
      return value == (val ? kFixedOne : kFixedZero);
    }
    static ColState fixed(bool val) {
      return ColState(val ? kFixedOne : kFixedZero);
    }
  };

  std::vector<ColState> colStates;
  std::vector<HighsCliqueTable::CliqueVar> fixingQueue;
  std::vector<HighsInt> incidentCliques;
  std::vector<HighsCliqueTable::CliqueVar> shortenedClique;

  void checkCompactClique(HighsInt cliqueId, HighsInt threshold,
                          HighsInt activeSize, HighsInt actualSize,
                          bool equality, HighsInt origin);

 public:
  void setCliqueTable(HighsCliqueTable* table) { this->table = table; }

  void rebuild(HighsCliqueTable& table);

  // the clique table is kept up to date whenever it is available (MIP
  // presolve), also while it is empty, since cliques can be added at any time
  // (e.g. by the impl-aware propagation) and a sub-MIP starts with the clique
  // table of its parent before its cliques are extracted (see issue #3707)
  bool isAvailable() const { return table != nullptr; }

  // appends a column, e.g. one added by presolve, which is in no clique
  void addCol() {
    if (!isAvailable()) return;
    colStates.emplace_back();
    table->resize(colStates.size());
  }

  bool fixCol(HighsInt col, bool val,
              std::vector<HighsCliqueTable::CliqueVar>& impliedFixings);

  void eliminateCol(HighsInt col);

  // adds the clique if it has a new edge. the implied fixings are returned in
  // impliedFixings (also if the clique was not added) and are already recorded
  // in the column states, so presolve must apply them. added is true if a
  // clique was added to the table. returns false if infeasible
  bool addClique(const HighsMipSolver& mipsolver,
                 HighsCliqueTable::CliqueVar* cliquevars,
                 HighsInt numcliquevars,
                 std::vector<HighsCliqueTable::CliqueVar>& impliedFixings,
                 bool& added);

  bool haveCommonClique(HighsCliqueTable::CliqueVar v1,
                        HighsCliqueTable::CliqueVar v2) const;

  bool substituteCol(HighsInt substCol, HighsCliqueTable::CliqueVar replacement,
                     std::vector<HighsCliqueTable::CliqueVar>& impliedFixings);

  // whether the column is in a clique that is still in use, i.e. it has
  // neither been fixed, eliminated nor substituted in the clique table
  bool isColInClique(HighsInt col) const {
    return !table->colDeleted[col] && (table->numCliques(col, false) != 0 ||
                                       table->numCliques(col, true) != 0);
  }
};

#endif
