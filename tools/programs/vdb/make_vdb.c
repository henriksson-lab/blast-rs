/* Writes a VDB database from a description on standard input; used by wgs.py. Built with the library libncbi-wvdb of ncbi-vdb.
 *
 * usage: make_vdb <include directory>... <schema> <type of the database> <new directory>
 *
 * Lines of the input, with fields separated by tabs:
 *   T <table>                              the columns and rows after this are for this table
 *   C <column> <bits of an element>
 *   O                                      the columns are complete
 *   R <row id>                             a new row
 *   V <number of the column> <elements> <bytes in hexadecimal>
 *   E                                      the end of the rows
 *   M <table> <path of the node> <bytes in hexadecimal>    metadata, after the end of the table
 */
#include <kdb/meta.h>
#include <klib/rc.h>
#include <vdb/cursor.h>
#include <vdb/database.h>
#include <vdb/manager.h>
#include <vdb/schema.h>
#include <vdb/table.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

rc_t RCExplain(rc_t rc, char *buffer, size_t bsize, size_t *num_writ);

static void check(rc_t rc, const char *what)
{
    if (rc) {
        char buffer[1000] = "";
        size_t written;
        RCExplain(rc, buffer, sizeof buffer, &written);
        fprintf(stderr, "%s: %s\n", what, buffer);
        exit(1);
    }
}

static size_t bytes(char *hex)
{
    size_t n = 0;
    unsigned x;
    for (char *p = hex; p[0] && p[1] && sscanf(p, "%2x", &x) == 1; p += 2)
        hex[n++] = (char)x;
    return n;
}

int main(int argc, char **argv)
{
    VDBManager *mgr;
    VSchema *schema;
    VDatabase *db;
    VTable *table = NULL;
    VCursor *cursor = NULL;
    uint32_t index[100], bits[100];
    int columns = 0, in_row = 0;
    long long next_row = 1;
    char *line = NULL;
    size_t size = 0;
    ssize_t len;

    if (argc < 5)
        return 2;
    check(VDBManagerMakeUpdate(&mgr, NULL), "manager");
    for (int i = 1; i < argc - 3; i++)
        check(VDBManagerAddSchemaIncludePath(mgr, "%s", argv[i]), argv[i]);
    check(VDBManagerMakeSchema(mgr, &schema), "schema");
    check(VSchemaParseFile(schema, "%s", argv[argc - 3]), argv[argc - 3]);
    check(VDBManagerCreateDB(mgr, &db, schema, argv[argc - 2], kcmInit | kcmMD5 | kcmParents, "%s", argv[argc - 1]), argv[argc - 1]);
    while ((len = getline(&line, &size, stdin)) > 0) {
        if (line[len - 1] == '\n')
            line[len - 1] = 0;
        char *f[4] = {line, "", "", ""};
        for (int i = 1; i < 4; i++) {
            char *tab = strchr(f[i - 1], '\t');
            if (!tab)
                break;
            *tab = 0;
            f[i] = tab + 1;
        }
        if ((line[0] == 'R' || line[0] == 'E') && in_row) {
            check(VCursorCommitRow(cursor), "commit of a row");
            check(VCursorCloseRow(cursor), "end of a row");
            in_row = 0;
        }
        switch (line[0]) {
        case 'T':
            check(VDatabaseCreateTable(db, &table, f[1], kcmInit | kcmMD5, "%s", f[1]), f[1]);
            check(VTableCreateCursorWrite(table, &cursor, kcmInsert), f[1]);
            columns = 0;
            next_row = 1;
            break;
        case 'C':
            check(VCursorAddColumn(cursor, &index[columns], "%s", f[1]), f[1]);
            bits[columns++] = atoi(f[2]);
            break;
        case 'O':
            check(VCursorOpen(cursor), "opening of the cursor");
            break;
        case 'R':
            if (atoll(f[1]) != next_row) {
                check(VCursorFlushPage(cursor), "flush");
                check(VCursorSetRowId(cursor, atoll(f[1])), "row id");
            }
            next_row = atoll(f[1]) + 1;
            check(VCursorOpenRow(cursor), "new row");
            in_row = 1;
            break;
        case 'V': {
            int c = atoi(f[1]);
            bytes(f[3]);
            check(VCursorWrite(cursor, index[c], bits[c], f[3], 0, atoll(f[2])), "write");
            break;
        }
        case 'E':
            check(VCursorCommit(cursor), "commit");
            check(VCursorRelease(cursor), "release of the cursor");
            check(VTableReindex(table), "index");
            check(VTableRelease(table), "release of the table");
            break;
        case 'M': {
            KMetadata *meta;
            KMDataNode *node;
            size_t n = bytes(f[3]);
            check(VDatabaseOpenTableUpdate(db, &table, "%s", f[1]), f[1]);
            check(VTableOpenMetadataUpdate(table, &meta), "metadata");
            check(KMetadataOpenNodeUpdate(meta, &node, "%s", f[2]), f[2]);
            check(KMDataNodeWrite(node, f[3], n), f[2]);
            KMDataNodeRelease(node);
            check(KMetadataCommit(meta), "commit of metadata");
            KMetadataRelease(meta);
            VTableRelease(table);
            break;
        }
        default:
            fprintf(stderr, "bad line %s\n", line);
            return 1;
        }
    }
    check(VDatabaseRelease(db), "release of the database");
    VSchemaRelease(schema);
    check(VDBManagerRelease(mgr), "release of the manager");
    return 0;
}
