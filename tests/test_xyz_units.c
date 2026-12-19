/*
 * test_xyz_units.c -- the unit of an .xyz file is the one its header states with an explicit token
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Coordinates are in Angstrom unless a header line states bohr. The parser used to look for the letters "bohr" anywhere
 * in a header line, so a title such as "bohrium complex" or "Bohr-Sommerfeld model" silently turned an Angstrom file into
 * a bohr file and shrank the molecule by a factor 1.89 (found by code reading, RELEASE_BLOCKERS B33). A unit is now
 * stated by a whole token: bohr, bohrs or a.u., units=au (also unit=, units=bohr), each case-insensitive and inside
 * brackets or punctuation if need be; angstrom or units=angstrom states the default. A line that names both units, or
 * two lines that name different ones, is refused with the line named; a bare "Au" (gold) states nothing.
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail = 0;

#define CHECK(cond, ...)                                       \
    do {                                                       \
        if (!(cond)) {                                         \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            g_fail = 1;                                        \
        }                                                      \
    } while (0)

#define ANG_TO_BOHR AIM_ANGSTROM_TO_BOHR

/* H2 at 1.0 along z with the given header lines (the first is the count) */
static int parse(const char *header_lines, aim_xyz_geometry *g)
{
    char text[2048];
    snprintf(text, sizeof(text), "2\n%sH 0.0 0.0 0.0\nH 0.0 0.0 1.0\n", header_lines);
    return aim_xyz_parse_buffer(text, strlen(text), 0, g);
}

int main(void)
{
    static const struct { const char *header; int bohr; const char *what; } stated[] = {
        {"a plain comment\n", 0, "no unit: Angstrom"},
        {"bohr\n", 1, "the word bohr"},
        {"Bohr\n", 1, "Bohr, in any case"},
        {"coordinates (bohr)\n", 1, "(bohr)"},
        {"coordinates in bohr.\n", 1, "bohr at the end of a sentence"},
        {"units=au charge=0 mult=1\n", 1, "units=au"},
        {"UNITS=AU\n", 1, "UNITS=AU"},
        {"units=bohr\n", 1, "units=bohr"},
        {"unit=a.u.\n", 1, "unit=a.u."},
        {"geometry in a.u.\n", 1, "a.u."},
        {"units=angstrom\n", 0, "units=angstrom states the default"},
        {"coordinates in Angstrom\n", 0, "Angstrom"},
        /* the letters of a unit inside a word or a name are not a unit */
        {"bohrium complex\n", 0, "bohrium"},
        {"Bohr-Sommerfeld model\n", 0, "Bohr-Sommerfeld"},
        {"unbohred_test\n", 0, "a word that contains the letters"},
        {"bohr_radius_scan 1.0\n", 0, "bohr_radius_scan"},
        {"Au atom of the cluster\n", 0, "a bare Au (gold) states no unit"},
        {"units=autumn\n", 0, "units= with another value"},
    };
    for (size_t i = 0; i < sizeof(stated) / sizeof(stated[0]); ++i) {
        aim_xyz_geometry g;
        const int32_t rc = parse(stated[i].header, &g);
        CHECK(rc == AIM_OK, "%s: parse (%d)", stated[i].what, (int)rc);
        if (rc != AIM_OK) continue;
        const double z = g.atom_xyz_bohr[5];
        const double expected = stated[i].bohr ? 1.0 : ANG_TO_BOHR;
        CHECK((g.units_were_bohr != 0) == (stated[i].bohr != 0) && fabs(z - expected) < 1e-12,
              "%s: bohr=%d, z = %.12f (expected %.12f)", stated[i].what, (int)g.units_were_bohr, z, expected);
        aim_xyz_geometry_free(&g);
    }

    /* the unit may be stated on any of several header lines */
    {
        aim_xyz_geometry g;
        const int32_t rc = parse("title line\nunits=au\ncharge=0\n", &g);
        CHECK(rc == AIM_OK && g.units_were_bohr && fabs(g.atom_xyz_bohr[5] - 1.0) < 1e-12, "bohr on the second comment line");
        if (rc == AIM_OK) aim_xyz_geometry_free(&g);
    }

    /* contradictory statements are refused, naming the line */
    static const char *const contradictory[] = {
        "coordinates in bohr, not angstrom\n",
        "units=bohr units=angstrom\n",
        "units=au\nunits=angstrom\n",
    };
    for (size_t i = 0; i < sizeof(contradictory) / sizeof(contradictory[0]); ++i) {
        aim_xyz_geometry g;
        const int32_t rc = parse(contradictory[i], &g);
        const char *detail = aim_last_error_detail();
        CHECK(rc == AIM_ERR_PARSE && strstr(detail, "xyz") != NULL && strstr(detail, "bohr") != NULL &&
                  strstr(detail, "angstrom") != NULL,
              "contradictory units %zu are refused (%d): '%s'", i, (int)rc, detail);
        if (rc == AIM_OK) aim_xyz_geometry_free(&g);
    }

    if (g_fail) return 1;
    printf("PASS: xyz units are stated by an explicit token\n");
    return 0;
}
