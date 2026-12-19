/*
 * test_result_schema.c — The array storage of the aim.result.v1 envelope: the schema and the specification say one thing
 *
 * schemas/aim-result-v1.schema.json lets a large array of the envelope live in a sibling AIM-H5 file. The specification
 * (CONVENTIONS.md 4.8, HOST_SYNC_SPEC.md) calls that file `<name>.aimh5` and puts the array in its `/aim/arrays` group; the
 * schema of 0.0.1 said `.h5` and `/arrays/`, which no file of aim ever used (aim wrote no envelope) and which broke AGENTS.md
 * invariant 6. This test reads the three files and fails when the schema and the specification part again. The schema is
 * validated against real envelopes with a JSON Schema validator outside the repository (see the migration note); this test
 * needs no library and no validator.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#  error "AIM_SOURCE_DIR is set by CMake"
#endif

static int failures;

#define CHECK(cond, msg)                                                  \
    do {                                                                  \
        if (!(cond)) {                                                    \
            fprintf(stderr, "FAIL: %s (line %d)\n", msg, __LINE__);       \
            ++failures;                                                   \
        }                                                                 \
    } while (0)

static char *read_text(const char *relative)
{
    char path[1024];
    if (snprintf(path, sizeof(path), "%s/%s", AIM_SOURCE_DIR, relative) >= (int)sizeof(path)) return NULL;
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long size = ftell(fp);
    if (size < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *text = (char *)malloc((size_t)size + 1u);
    if (!text) { fclose(fp); return NULL; }
    size_t got = fread(text, 1u, (size_t)size, fp);
    fclose(fp);
    text[got] = '\0';
    return text;
}

int main(void)
{
    char *schema = read_text("schemas/aim-result-v1.schema.json");
    char *host_sync = read_text("HOST_SYNC_SPEC.md");
    char *conventions = read_text("CONVENTIONS.md");
    CHECK(schema && host_sync && conventions, "the schema, HOST_SYNC_SPEC.md and CONVENTIONS.md are readable");
    if (schema && host_sync && conventions) {
        /* the schema: the file is a sibling .aimh5, the dataset lies below /aim/arrays (a backslash is doubled in JSON) */
        CHECK(strstr(schema, "\"pattern\": \"^[A-Za-z0-9_.-]+\\\\.aimh5$\"") != NULL,
              "the schema names the sibling file <name>.aimh5");
        CHECK(strstr(schema, "\"pattern\": \"^/aim/arrays/[A-Za-z][A-Za-z0-9_.-]*$\"") != NULL,
              "the schema names the dataset /aim/arrays/<name>");
        CHECK(strstr(schema, "\\\\.h5$") == NULL, "the schema no longer asks for a .h5 file");
        CHECK(strstr(schema, "\"^/arrays/") == NULL, "the schema no longer asks for a /arrays/ dataset");
        CHECK(strstr(schema, "\"const\": \"aim.result.v1\"") != NULL, "the envelope is still aim.result.v1");

        /* the specification says the same */
        CHECK(strstr(host_sync, "\"file\": \"<name>.aimh5\", \"dataset\": \"/aim/arrays/<name>\"") != NULL,
              "HOST_SYNC_SPEC.md spells the storage as the schema does");
        CHECK(strstr(host_sync, "\"file\": \"<name>.h5\"") == NULL, "HOST_SYNC_SPEC.md has no .h5 storage file");
        CHECK(strstr(host_sync, "`/aim/result_v1` + `/aim/arrays`") != NULL,
              "HOST_SYNC_SPEC.md names /aim/result_v1 and /aim/arrays");
        CHECK(strstr(conventions, "`result_v1/`") != NULL && strstr(conventions, "`arrays/`") != NULL,
              "CONVENTIONS.md lists arrays/ and result_v1/ in /aim");
    }
    free(schema);
    free(host_sync);
    free(conventions);
    if (failures) {
        fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    printf("PASS: schemas/aim-result-v1.schema.json and the specification both say <name>.aimh5 and /aim/arrays/<name>.\n");
    return 0;
}
