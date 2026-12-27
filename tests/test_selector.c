/*
 * test_selector.c - The registry of candidate selector fields
 *
 * Checks the tier rule on every entry, the exact set of green entries, the lookup, the bounds of the accessor and that
 * the rule is a pure function of the marks. The agreement of the table with its JSON source is a separate test
 * (selector_registry_generated).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include <stdio.h>
#include <string.h>

#define CHECK(cond) do { if (!(cond)) { printf("FAIL: %s (line %d)\n", #cond, __LINE__); return 1; } } while (0)

int main(void)
{
    int32_t n = aim_selector_count();
    CHECK(n >= 10);

    int32_t green = 0;
    for (int32_t i = 0; i < n; ++i) {
        aim_selector_info s;
        CHECK(aim_selector_get(i, &s) == AIM_OK);
        CHECK(s.id && s.id[0] && s.field && s.field[0] && s.verdict);
        int32_t met = 0, open = 0;
        for (int k = 0; k < 5; ++k) {
            CHECK(s.marks[k] >= AIM_MARK_NO && s.marks[k] <= AIM_MARK_OPEN);
            met += (s.marks[k] == AIM_MARK_YES || s.marks[k] == AIM_MARK_NA);
            open += (s.marks[k] == AIM_MARK_OPEN);
        }
        CHECK(s.marks_met == met);
        CHECK(s.tier == aim_selector_tier_of_marks(s.marks));
        CHECK(s.tier == (met == 5 ? AIM_TIER_GREEN : (met == 4 ? AIM_TIER_YELLOW : AIM_TIER_RED)));
        int32_t best = met + open;
        CHECK(s.best_case_tier == (best == 5 ? AIM_TIER_GREEN : (best == 4 ? AIM_TIER_YELLOW : AIM_TIER_RED)));
        CHECK(s.best_case_tier >= s.tier);
        if (s.tier == AIM_TIER_GREEN) {
            ++green;
            CHECK(strcmp(s.verdict, "admissible") == 0);
        } else {
            CHECK(strcmp(s.verdict, "admissible") != 0);
        }
        /* ids are unique and found at their own index */
        CHECK(aim_selector_find(s.id) == i);
    }
    /* the green selectors are the density, the monotone functions of the density, and Gamma_MC in the laboratory frame */
    CHECK(green == 3);
    aim_selector_info lab, body;
    CHECK(aim_selector_get(aim_selector_find("gamma_MC_lab"), &lab) == AIM_OK);
    CHECK(aim_selector_get(aim_selector_find("gamma_MC"), &body) == AIM_OK);
    CHECK(lab.tier == AIM_TIER_GREEN && strcmp(lab.slice, "laboratory frame") == 0 && strstr(lab.note, "lab_pinned") != NULL);
    CHECK(body.tier == AIM_TIER_RED && strcmp(body.slice, "body frame") == 0 && strcmp(body.verdict, "open") == 0);
    CHECK(strcmp(lab.field, body.field) == 0);
    int32_t i_rho = aim_selector_find("rho");
    int32_t i_j0 = aim_selector_find("J0_space");
    int32_t i_prop = aim_selector_find("rho_prop");
    CHECK(i_rho >= 0 && i_j0 >= 0 && i_prop >= 0);
    aim_selector_info s;
    CHECK(aim_selector_get(i_j0, &s) == AIM_OK);
    CHECK(s.tier == AIM_TIER_YELLOW && s.best_case_tier == AIM_TIER_GREEN && strstr(s.alias, "Gamma_e") != NULL);
    CHECK(s.marks[0] == AIM_MARK_OPEN && s.marks[1] == AIM_MARK_YES && strcmp(s.verdict, "provisional") == 0);
    int32_t i_st = aim_selector_find("J0_spacetime");
    CHECK(i_st >= 0);
    CHECK(aim_selector_get(i_st, &s) == AIM_OK);
    CHECK(s.tier == AIM_TIER_YELLOW && s.best_case_tier == AIM_TIER_GREEN && strcmp(s.verdict, "provisional") == 0);
    CHECK(aim_selector_get(i_prop, &s) == AIM_OK);
    CHECK(s.tier == AIM_TIER_RED && s.best_case_tier == AIM_TIER_GREEN && strcmp(s.verdict, "open") == 0);

    CHECK(aim_selector_find("no such selector") == -1);
    CHECK(aim_selector_find(NULL) == -1);
    CHECK(aim_selector_get(-1, &s) == AIM_ERR_ARG);
    CHECK(aim_selector_get(n, &s) == AIM_ERR_ARG);
    CHECK(aim_selector_get(0, NULL) == AIM_ERR_ARG);

    /* the rule on hand-made marks: 5 yes green, 4 yes yellow (any fifth value), 3 or fewer red; a mark that does not apply (na) counts, open and failed marks do not */
    int32_t five[5] = {1, 1, 1, 1, 1}, four[5] = {1, 1, 1, 1, 0}, four_open[5] = {1, 1, 1, 1, 3}, three_na[5] = {1, 1, 1, 2, 2};
    CHECK(aim_selector_tier_of_marks(five) == AIM_TIER_GREEN);
    CHECK(aim_selector_tier_of_marks(four) == AIM_TIER_YELLOW);
    CHECK(aim_selector_tier_of_marks(four_open) == AIM_TIER_YELLOW);
    CHECK(aim_selector_tier_of_marks(three_na) == AIM_TIER_GREEN);
    int32_t three_open[5] = {1, 1, 1, 3, 3};
    CHECK(aim_selector_tier_of_marks(three_open) == AIM_TIER_RED);
    CHECK(aim_selector_tier_of_marks(NULL) == AIM_ERR_ARG);

    printf("PASS: selector registry (%d entries, %d green)\n", (int)n, (int)green);
    return 0;
}
