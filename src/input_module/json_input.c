/* json_input.c - JSON input support for paralleltestbed.
 *
 * Accepts a .json input whose structure mirrors the existing XML 1:1, converts it to an
 * in-memory XML document, and hands it to load_configuration_from_doc() so all the
 * existing, tested field-mapping logic (extract_element_*) is reused unchanged.
 *
 * JSON <-> XML mapping (generic, no per-benchmark-type code):
 *   { "run": {...}, "method": {"@name":"coshade", ...}, ... }
 *     -> <xml><run>...</run><method name="coshade">...</method>...</xml>
 *   object key           -> <key>...</key>   (recurse into the object's children)
 *   key starting with @  -> attribute of the ENCLOSING element ("@fx" -> fx="...")
 *   reserved key "x"     -> the TEXT of the enclosing element, so that an element
 *                           with both attributes and a value can be written as an
 *                           object: {"@fx": 1.5, "x": [1,2,3]} -> <point fx="1.5">1,2,3</point>
 *   key starting with _  -> a COMMENT: removed before anything else reads the
 *                           document, whatever it holds (json_strip_comments)
 *   key not in the grammar -> a WARNING, and removed with whatever it holds before
 *                           anything judges it (json_drop_unknown): the XML route
 *                           never looks inside an element it does not know
 *   array of scalars     -> comma-joined text (item: string verbatim, number as below)
 *   array of arrays or
 *   array of objects     -> the element REPEATS, once per item -- which is how the XML
 *                           writes several <point>s, and the only shape in this grammar
 *                           that repeats at all: anywhere but problem.point such an
 *                           array is refused (json_find_bad_repeat)
 *   string scalar        -> text verbatim
 *   number scalar        -> integer when whole and below 1e15, else the shortest text
 *                           strtod reads back as the same double; -0 keeps its sign;
 *                           a literal outside the range of a double is refused
 *   true/false           -> 1/0, as a scalar or an attribute (NOT inside a vector: see
 *                           emit_text_value)
 *
 * A key may appear once per object; a second one is refused (json_find_duplicate).
 *
 * lb/ub accept either a JSON array of numbers (readable) or a single JSON string (to
 * preserve Fortran "-5d0" notation); both become the same comma-separated <lb>/<ub> text.
 *
 * ANYTHING THIS CANNOT EXPRESS IS AN ERROR WITH A PATH, not a silent omission. The
 * conversion used to drop every array item that was not a number or a string, so
 * {"lb": [1, true]} became <lb>1</lb> and the complaint that finally reached the user
 * was the bounds check counting one value where <dim> said three -- a message about a
 * different element than the one that was wrong. Every refusal below names the item as
 * the JSON writes it ("problem.lb[1]: unsupported item").
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <strings.h>   /* strcasecmp: an extension has no case */
#include <ctype.h>
#include <math.h>      /* signbit, isfinite: sb_put_num, emit_number */
#include <libxml/parser.h>
#include <libxml/tree.h>
#include <structure_paralleltestbed.h>
#include <input_module.h>
#include <cJSON.h>
#include <input_fields.h>

/* Shared body of the former load_configuration_XML, defined in input_module.c. */
int load_configuration_from_doc(xmlDocPtr doc, char *docname, experiment_total *exptotal);

/* Is this input JSON?  (declared in input_module.h)
 *
 * Two questions, asked in this order.
 *
 * The NAME first, and WITHOUT CASE. The dispatch used to compare the last five
 * bytes with strcmp, so input.JSON -- which is what more than one editor and
 * more than one download in this tree produce -- went down the XML path,
 * libxml2 refused the opening brace, and the report was "Error in load
 * configuration" with not a word about the extension. Nothing on this cluster
 * gives a file extension a case-sensitive meaning.
 *
 * Then the CONTENT, for the file whose name says nothing: an input written to a
 * .txt, a .in, or a name with no extension at all is still JSON if it starts
 * with an object. One byte decides -- the first that is not whitespace -- and
 * it can only ever ADD a file to the JSON path, never take one away: an XML
 * document starts with '<' or with its declaration, never with '{'. A file that
 * is neither still reaches libxml2 and is refused there, exactly as before.
 *
 * It lives HERE, in one place, and not at each of its two call sites. It had
 * two: create_expetiment_struct and run_dump_config, the second a deliberate
 * copy of the first "because what this mode has to reproduce is which loader
 * runs". Reproducing a line is not the same as running it, and the copy is
 * precisely what went stale -- --dump-config kept sending input.JSON to the XML
 * loader after the real run stopped doing so, which would have made the
 * measuring instrument of the whole parity task disagree with the program it
 * measures. */
int input_is_json(const char *path)
{
    size_t n;
    FILE *f;
    int ch;
    int brace = 0;

    if (path == NULL) return 0;
    n = strlen(path);
    if (n >= 5 && strcasecmp(path + n - 5, ".json") == 0) return 1;

    f = fopen(path, "rb");
    if (f == NULL) return 0;   /* unreadable: let the XML loader report it */
    while ((ch = fgetc(f)) != EOF) {
        if (ch == ' ' || ch == '\t' || ch == '\n' ||
            ch == '\r' || ch == '\f' || ch == '\v') continue;
        brace = (ch == '{');
        break;
    }
    fclose(f);
    return brace;
}

/* The key that gives an element its text when the element is written as an object
   because it also has attributes. "x" is the point vector's name everywhere else in
   this program (bench.X0), and <point> is the only element in the grammar that has
   both an attribute and a value. */
#define JSON_TEXT_KEY "x"

/* ---- growable string buffer ---- */
typedef struct { char *p; size_t len, cap; } sbuf;

static void sb_oom(void){
    fprintf(stderr, "JSON input: out of memory building the XML document\n");
    exit(1);
}

static void sb_init(sbuf *s){
    s->cap = 4096; s->len = 0; s->p = (char*)malloc(s->cap);
    if (s->p == NULL) sb_oom();
    s->p[0] = 0;
}

static void sb_ensure(sbuf *s, size_t extra){
    if (s->len + extra + 1 > s->cap){
        char *q;
        while (s->len + extra + 1 > s->cap) s->cap *= 2;
        q = (char*)realloc(s->p, s->cap);
        /* checked AFTER the write, like every other allocation in the loaders:
           realloc returning NULL leaves the old block alive, and assigning it
           straight into s->p would lose it and then be written through. */
        if (q == NULL) sb_oom();
        s->p = q;
    }
}

static void sb_puts(sbuf *s, const char *t){
    size_t n = strlen(t);
    sb_ensure(s, n);
    memcpy(s->p + s->len, t, n);
    s->len += n; s->p[s->len] = 0;
}

/* append one char, XML-escaping the markup-significant ones.
 *
 * The quote was missing, and this helper writes attribute values as well as
 * element text: emit_children puts the @name of a method inside name="...".
 * A JSON name of  saCeSS" other="x  therefore closed the attribute and opened
 * another one, and the result was not malformed -- it was well-formed XML
 * describing a different configuration, which parsed cleanly and ran. That is
 * the whole reason to escape rather than to check.
 *
 * The apostrophe goes with it. Neither needs escaping in element text, but
 * &quot; and &apos; are valid there too and libxml2 gives back the original
 * character on both sides, so one rule for both positions is enough. */
static void sb_putc_esc(sbuf *s, char c){
    switch (c){
        case '&':  sb_puts(s, "&amp;");  break;
        case '<':  sb_puts(s, "&lt;");   break;
        case '>':  sb_puts(s, "&gt;");   break;
        case '"':  sb_puts(s, "&quot;"); break;
        case '\'': sb_puts(s, "&apos;"); break;
        default: { char b[2] = { c, 0 }; sb_puts(s, b); }
    }
}

static void sb_puts_esc(sbuf *s, const char *t){ for (; *t; ++t) sb_putc_esc(s, *t); }

/* offset of the first C0 control character in a string, or -1.
 *
 * A JSON string may hold any control character -- written as a u-escape, and
 * cJSON accepts the raw byte too. An XML 1.0 document may hold none of them
 * except tab, newline and return, in text or in an attribute, escaped or not:
 * there is no spelling of U+0001 that a conforming parser will take. They were
 * copied into the generated markup as they came, libxml2 refused the result,
 * and the whole of what reached the user was "generated XML failed to parse"
 * -- which names neither the key nor the byte, and points at a document the
 * user never wrote. Caught here instead, while the key is still in hand. */
static int str_ctrl_offset(const char *t){
    size_t i;
    for (i = 0; t[i] != '\0'; ++i){
        unsigned char c = (unsigned char) t[i];
        if (c < 0x20 && c != '\t' && c != '\n' && c != '\r') return (int) i;
    }
    return -1;
}

/* number -> text: the SHORTEST text that names the same double.
 *
 * Whole numbers below 1e15 print as integers ("37", not "37.0"): the integer
 * fields are read with strtol, which stops at a '.'. The range test comes
 * FIRST: (long long)v is undefined for |v| >= 2^63, and it used to be evaluated
 * before the test that keeps such a v out of this branch.
 *
 * Everything else prints with the fewest significant digits -- 15, 16 or 17 --
 * that strtod reads back as the very same double. Fifteen do not always: 1.2345678901234567
 * and the double next to it both print as 1.23456789012346. Seventeen always do
 * (DBL_DECIMAL_DIG, the round-trip width of binary64) and used to be the only
 * width, so 0.1 went to the parser as 0.10000000000000001: the same double in
 * up to 24 bytes a coordinate, and a JSON <point> hit HPCOPT_POINT_TEXT_MAX at
 * about dim 4200 where its XML spelling passed at dim 10000. The shortest
 * round-trip text is never longer than that, and for a value written with few
 * digits it is as short as the author wrote it.
 *
 * -0 keeps its sign. The integer branch printed (long long)-0.0, which is 0,
 * so "lb": [-0.0] reached the parser as +0 while <lb>-0</lb> stays -0.
 *
 * The caller guarantees v is finite (emit_number). */
static void sb_put_num(sbuf *s, double v){
    char b[64];
    int prec;
    if (v == 0.0 && signbit(v)){ sb_puts(s, "-0"); return; }
    if (v < 1e15 && v > -1e15 && v == (double)(long long)v){
        snprintf(b, sizeof b, "%lld", (long long)v);
        sb_puts(s, b);
        return;
    }
    for (prec = 15; prec <= 17; prec++){
        snprintf(b, sizeof b, "%.*g", prec, v);
        if (prec == 17 || strtod(b, NULL) == v) break;
    }
    sb_puts(s, b);
}

/* ---- conversion context ----
 * The XML being built plus the first refusal. Only the first is kept: the emitters
 * return 0 all the way up as soon as one is set, and the half-built document is
 * thrown away, so a second message could only describe the wreckage of the first. */
typedef struct {
    sbuf out;
    char err[512];          /* "" while the conversion is clean */
} jconv;

static void jconv_err(jconv *c, const char *fmt, ...){
    va_list ap;
    if (c->err[0] != '\0') return;
    va_start(ap, fmt);
    vsnprintf(c->err, sizeof c->err, fmt, ap);
    va_end(ap);
}

/* a JSON number, refused when it is not a finite double. JSON has no spelling
 * for an infinity or a NaN, so a non-finite value here is a literal outside the
 * range of a double, which cJSON's parse_number marks with a NaN (see the note
 * there): one past the largest double (1e400, which strtod reads as an
 * infinity), or below the smallest normal one (1e-400 read as 0, 1e-310 as a
 * denormal). strtod says ERANGE for all three and the XML route refuses the
 * same literals with ERROR[44] (hpcopt_num_parse); this route read them as
 * values without a word -- 1e400 reached the parser as "inf" and was accepted
 * as an unbounded side in lb/ub/cl/cu. An infinite bound is written as the
 * STRING "-inf", which is how every shipped input says it. */
static int emit_number(jconv *c, double v, const char *path){
    if (!isfinite(v)){
        jconv_err(c, "%s: number outside the range of a double", path);
        return 0;
    }
    sb_put_num(&c->out, v);
    return 1;
}

/* a JSON path for messages: "problem.point[0]" -- built into the caller's buffer so
   nothing here allocates on the error path. */
static void jpath(char *buf, size_t n, const char *parent, const char *key){
    if (parent == NULL || parent[0] == '\0') snprintf(buf, n, "%s", key);
    else                                     snprintf(buf, n, "%s.%s", parent, key);
}

/* a string, wherever one is written: element text, a vector item, or the value
   of an attribute. Refused when it holds a control character XML cannot carry,
   naming the JSON path it came from. */
static int emit_string(jconv *c, const char *t, const char *path){
    int at = str_ctrl_offset(t);
    if (at >= 0){
        jconv_err(c, "%s: control character 0x%02X at byte %d cannot be written "
                     "into XML", path, (unsigned char) t[at], at);
        return 0;
    }
    sb_puts_esc(&c->out, t);
    return 1;
}

/* a scalar: the value of an attribute, or of an element with no children.
   true/false become 1/0 because that is what the XML flags (<output>, <verbose>)
   already hold. */
static int emit_scalar(jconv *c, const cJSON *v, const char *path){
    if (cJSON_IsString(v))      return emit_string(c, v->valuestring, path);
    else if (cJSON_IsNumber(v)) return emit_number(c, v->valuedouble, path);
    else if (cJSON_IsBool(v))   sb_puts(&c->out, cJSON_IsTrue(v) ? "1" : "0");
    else { jconv_err(c, "%s: unsupported value", path); return 0; }
    return 1;
}

/* the TEXT of an element: one scalar, or an array of scalars comma-joined.
 *
 * A vector item may be a number or a string ("-5d0" keeps the Fortran notation) and
 * nothing else. true is NOT accepted here although it is accepted as a scalar: a
 * boolean among the bounds or the coordinates of a point is a mistake in the input,
 * and turning it into 1 would put a silent value into <lb> that no one wrote. */
static int emit_text_value(jconv *c, const cJSON *v, const char *path){
    if (cJSON_IsArray(v)){
        const cJSON *e;
        int i = 0, first = 1;
        cJSON_ArrayForEach(e, v){
            char ip[544];
            if (!cJSON_IsString(e) && !cJSON_IsNumber(e)){
                jconv_err(c, "%s[%d]: unsupported item", path, i);
                return 0;
            }
            if (!first) sb_puts(&c->out, ",");
            first = 0;
            snprintf(ip, sizeof ip, "%s[%d]", path, i);
            if (cJSON_IsString(e)){
                if (!emit_string(c, e->valuestring, ip)) return 0;
            } else if (!emit_number(c, e->valuedouble, ip)) return 0;
            i++;
        }
        return 1;
    }
    return emit_scalar(c, v, path);
}

static int emit_children(jconv *c, const cJSON *obj, const char *path);

/* one element written as a JSON object: <key a="1" b="2">text<child/>...</key> */
static int emit_element(jconv *c, const char *key, const cJSON *obj, const char *path){
    const cJSON *child, *text;
    char sub[512];

    sb_puts(&c->out, "<"); sb_puts(&c->out, key);
    cJSON_ArrayForEach(child, obj){
        if (child->string == NULL || child->string[0] != '@') continue;
        sb_puts(&c->out, " ");
        sb_puts(&c->out, child->string + 1);   /* validated by json_bad_key */
        sb_puts(&c->out, "=\"");
        jpath(sub, sizeof sub, path, child->string);
        if (!emit_scalar(c, child, sub)) return 0;
        sb_puts(&c->out, "\"");
    }
    sb_puts(&c->out, ">");

    text = cJSON_GetObjectItemCaseSensitive(obj, JSON_TEXT_KEY);
    if (text != NULL){
        jpath(sub, sizeof sub, path, JSON_TEXT_KEY);
        if (!emit_text_value(c, text, sub)) return 0;
    }
    if (!emit_children(c, obj, path)) return 0;

    sb_puts(&c->out, "</"); sb_puts(&c->out, key); sb_puts(&c->out, ">");
    return 1;
}

/* An array REPEATS its element when its items are themselves arrays or objects, and is
   a single comma-separated vector otherwise. The first item decides, and emit_text_value
   / the loop below reject the items that disagree with it -- so [[1,2],3] and [1,[2,3]]
   both stop at index 1 instead of one of them quietly losing an item. */
static int json_array_repeats(const cJSON *arr){
    const cJSON *first = arr->child;
    return first != NULL && (cJSON_IsObject(first) || cJSON_IsArray(first));
}

/* emit the children of a JSON object as XML elements */
static int emit_children(jconv *c, const cJSON *obj, const char *path){
    const cJSON *child;
    char cp[512];

    cJSON_ArrayForEach(child, obj){
        const char *key = child->string;
        if (key == NULL) continue;
        if (key[0] == '@') continue;                        /* the parent's attribute */
        if (strcmp(key, JSON_TEXT_KEY) == 0) continue;      /* the parent's text */
        jpath(cp, sizeof cp, path, key);

        if (cJSON_IsObject(child)){
            if (!emit_element(c, key, child, cp)) return 0;
        } else if (cJSON_IsArray(child) && json_array_repeats(child)){
            const cJSON *item;
            int i = 0;
            char ip[544];
            cJSON_ArrayForEach(item, child){
                snprintf(ip, sizeof ip, "%s[%d]", cp, i);
                if (cJSON_IsObject(item)){
                    if (!emit_element(c, key, item, ip)) return 0;
                } else if (cJSON_IsArray(item)){
                    sb_puts(&c->out, "<"); sb_puts(&c->out, key); sb_puts(&c->out, ">");
                    if (!emit_text_value(c, item, ip)) return 0;
                    sb_puts(&c->out, "</"); sb_puts(&c->out, key); sb_puts(&c->out, ">");
                } else {
                    jconv_err(c, "%s[%d]: unsupported item", cp, i);
                    return 0;
                }
                i++;
            }
        } else {
            sb_puts(&c->out, "<"); sb_puts(&c->out, key); sb_puts(&c->out, ">");
            if (!emit_text_value(c, child, cp)) return 0;
            sb_puts(&c->out, "</"); sb_puts(&c->out, key); sb_puts(&c->out, ">");
        }
    }
    return 1;
}

/* JSON keys become XML element names verbatim, and nothing checked them. A key
 * with a space or a bracket in it produced malformed XML, which libxml2 then
 * refused with "generated XML failed to parse" -- a message that names neither
 * the key nor anything else useful. Checked here instead, where the key is
 * still in hand, against the ASCII subset of the XML Name production: that is
 * what every key in the shipped inputs already is. */
static int xml_name_ok(const char *k){
    size_t i;
    if (k == NULL || k[0] == '\0') return 0;
    if (!isalpha((unsigned char) k[0]) && k[0] != '_') return 0;
    for (i = 1; k[i] != '\0'; ++i){
        char c = k[i];
        if (!isalnum((unsigned char) c) && c != '_' && c != '-' && c != '.')
            return 0;
    }
    return 1;
}

/* first key in the document that cannot be an element (or attribute) name, or NULL.
 * "@fx" is an attribute, so it is "fx" that has to be a valid XML name -- and "@"
 * alone therefore fails, which is what it should do. The recursion follows objects
 * inside arrays as well: an unusable key in a <point> item would otherwise reach
 * libxml2 as malformed markup and come back as "generated XML failed to parse". */
static const char *json_bad_key(const cJSON *obj){
    const cJSON *child;
    cJSON_ArrayForEach(child, obj){
        const char *key = child->string;
        if (!key) continue;
        if (!xml_name_ok(key[0] == '@' ? key + 1 : key)) return key;
        if (cJSON_IsObject(child)){
            const char *bad = json_bad_key(child);
            if (bad) return bad;
        } else if (cJSON_IsArray(child)){
            const cJSON *item;
            cJSON_ArrayForEach(item, child){
                if (cJSON_IsObject(item)){
                    const char *bad = json_bad_key(item);
                    if (bad) return bad;
                }
            }
        }
    }
    return NULL;
}

/* KEYS BEGINNING WITH '_' ARE COMMENTS.
 *
 * JSON has no comment syntax, and an input is a document people annotate:
 * which campaign, why this budget, what the two solvers of a roulette are for.
 * The convention, and the only one this loader knows, is a key whose first
 * character is '_' -- "_comment", "_why", "_" -- anywhere in the document,
 * inside a <point> object as well. Its value can be anything, null and nested
 * arrays included, because nothing ever reads it: the key is detached and freed
 * here, before the duplicate check, the element-name check, the unknown-key
 * warning and the conversion, so none of them has an opinion about it. Before
 * this, "_comment" became an element <_comment> and the unknown-key check
 * reported it as a mistake on every run. No field of the grammar begins with
 * '_' (tools/input_fields.py), and the schema accepts such keys everywhere. */
static void json_strip_comments(cJSON *obj){
    cJSON *child = obj->child;
    while (child != NULL){
        cJSON *next = child->next;
        if (child->string != NULL && child->string[0] == '_'){
            cJSON_Delete(cJSON_DetachItemViaPointer(obj, child));
        } else if (cJSON_IsObject(child)){
            json_strip_comments(child);
        } else if (cJSON_IsArray(child)){
            cJSON *item;
            cJSON_ArrayForEach(item, child)
                if (cJSON_IsObject(item)) json_strip_comments(item);
        }
        child = next;
    }
}

/* A KEY WRITTEN TWICE IN ONE OBJECT IS REFUSED.
 *
 * cJSON keeps both, and the conversion turned both into elements, so what the
 * run used depended on which reader asked: extract_element_uniq walks every
 * child and keeps the LAST <verbose>, extract_init_node stops at the FIRST
 * <run>. Python's json keeps the last of anything, so one input meant one thing
 * to the program and possibly another to every script that reads it -- and two
 * "@fx" in a point became fx="1" fx="2", which libxml2 refused as "generated
 * XML failed to parse". RFC 8259 leaves duplicate names to the implementation;
 * this one refuses them and names the key by its path, in the object where it
 * repeats. Writes the path into `out` and returns 1 for the first duplicate
 * found, 0 when there is none. */
static int json_find_duplicate(const cJSON *obj, const char *path, char *out, size_t n){
    const cJSON *a, *b;
    char sub[512];

    cJSON_ArrayForEach(a, obj){
        if (a->string == NULL) continue;
        for (b = a->next; b != NULL; b = b->next)
            if (b->string != NULL && strcmp(a->string, b->string) == 0){
                jpath(out, n, path, a->string);
                return 1;
            }
    }
    cJSON_ArrayForEach(a, obj){
        if (a->string == NULL) continue;
        jpath(sub, sizeof sub, path, a->string);
        if (cJSON_IsObject(a)){
            if (json_find_duplicate(a, sub, out, n)) return 1;
        } else if (cJSON_IsArray(a)){
            const cJSON *item;
            int i = 0;
            char ip[544];
            cJSON_ArrayForEach(item, a){
                if (cJSON_IsObject(item)){
                    snprintf(ip, sizeof ip, "%s[%d]", sub, i);
                    if (json_find_duplicate(item, ip, out, n)) return 1;
                }
                i++;
            }
        }
    }
    return 0;
}

/* AN ARRAY THAT REPEATS ITS ELEMENT IS THE GRAMMAR OF problem.point ONLY.
 *
 * An array whose items are arrays or objects becomes one element per item
 * (json_array_repeats), which is how several <point>s are written. Everywhere
 * else the grammar has one element per key, and the repetition was a silent
 * choice by the reader again: "lb": [[0,0],[1,1]] became two <lb> and the bounds
 * were the second; "method": [{...},{...}] became two <method> and the run used
 * the first. Design D-J promised a named error here and it was never written.
 * The items of problem.point may be objects, and their own keys follow the same
 * rule: "x" holding an array of arrays is refused as well. */
#define JSON_REPEAT_PATH "problem.point"

static int json_find_bad_repeat(const cJSON *obj, const char *path, char *out, size_t n){
    const cJSON *child;
    char sub[512];

    cJSON_ArrayForEach(child, obj){
        if (child->string == NULL) continue;
        jpath(sub, sizeof sub, path, child->string);
        if (cJSON_IsObject(child)){
            if (json_find_bad_repeat(child, sub, out, n)) return 1;
        } else if (cJSON_IsArray(child) && json_array_repeats(child)){
            const cJSON *item;
            int i = 0;
            char ip[544];
            if (strcmp(sub, JSON_REPEAT_PATH) != 0){
                snprintf(out, n, "%s", sub);
                return 1;
            }
            cJSON_ArrayForEach(item, child){
                if (cJSON_IsObject(item)){
                    snprintf(ip, sizeof ip, "%s[%d]", sub, i);
                    if (json_find_bad_repeat(item, ip, out, n)) return 1;
                }
                i++;
            }
        }
    }
    return 0;
}

/* UNKNOWN KEYS WERE CONVERTED AND THEN DROPPED WITHOUT A WORD.
 *
 * A key the grammar does not have becomes a perfectly good XML element, the
 * generated document parses, and input_module.c never asks for that element --
 * so "maxTime" for "maxtime", "migration_time" for "migration_max_time", or a
 * field copied from another program simply had no effect, and the run went on
 * with the default for a setting whose author believes they changed it.
 *
 * Reported HERE, before the conversion, and as KEYS: the author wrote
 * "max_time" inside "parallelization", not <max_time> inside a document this
 * file generated. input_module.c makes the same check on the XML side and is
 * switched off around the call below, so each input is reported once, in its
 * own spelling.
 *
 * The whitelist is include/input/input_fields.h, generated from
 * tools/input_fields.py -- the table inputs/json/schema.json comes from as
 * well, so the warning and the schema that documents it cannot drift apart.
 *
 * A WARNING and not a refusal: an unknown key is a mistake this file can name
 * without deciding the input is unusable, and the exit code stays what the
 * conversion and the validators make it.
 *
 * AND THE KEY IS DROPPED, WITH WHATEVER IT HOLDS, before anything else judges
 * the document. It used to stay in until the conversion, so its CONTENT was
 * checked as if it were a field: "foo": 1e400 or "foo": null exited 1 naming
 * run.foo, a key twice inside it was a duplicate, an array of arrays a
 * repeating element -- while the XML route warns about <foo> and never looks
 * inside an element it does not know. What such a key holds is now never
 * examined. Its NAME still is: a key that cannot be an XML element name ("max
 * time") is something no XML input can say at all, and it is refused as it
 * was, by returning it.
 *
 * An unknown key is NOT recursed into, for the same reason the XML walk does
 * not: there is nothing to check the inside of a block against when the block
 * itself is not in the grammar, and one mistake would be reported as a dozen.
 */
#define JSON_DOC_LABEL "(document)"   /* the root object has no path of its own */

static const char *json_drop_unknown(cJSON *obj, const char *path)
{
    cJSON *child = obj->child;
    char sub[512];

    while (child != NULL){
        cJSON *next = child->next;
        const char *key = child->string;

        if (key == NULL){                           /* an array item has no key */
            child = next;
            continue;
        }
        if (!hpcopt_input_is_known(path, key)){
            if (!xml_name_ok(key[0] == '@' ? key + 1 : key)) return key;
            fprintf(stderr, "WARNING: unknown key \"%s\" in \"%s\" ignored\n",
                    key, path[0] == '\0' ? JSON_DOC_LABEL : path);
            cJSON_Delete(cJSON_DetachItemViaPointer(obj, child));
            child = next;
            continue;
        }
        jpath(sub, sizeof sub, path, key);
        /* descended into only when the key is itself a section of the grammar */
        if (hpcopt_input_keys(sub) != NULL){
            const char *bad = NULL;
            if (cJSON_IsObject(child)) bad = json_drop_unknown(child, sub);
            else if (cJSON_IsArray(child)){
                /* "point" is written as an array whose items are objects, and
                   each item has the keys of the element: "@fx" and the reserved
                   "x" */
                cJSON *item;
                cJSON_ArrayForEach(item, child)
                    if (bad == NULL && cJSON_IsObject(item))
                        bad = json_drop_unknown(item, sub);
            }
            if (bad != NULL) return bad;
        }
        child = next;
    }
    fflush(stderr);
    return NULL;
}

/* whole JSON document -> XML string (caller frees), or NULL with c->err set */
static char *json_to_xml(const cJSON *root, jconv *c){
    sb_init(&c->out);
    c->err[0] = '\0';
    sb_puts(&c->out, "<?xml version=\"1.0\"?>\n<xml>");
    if (!emit_children(c, root, "")){
        free(c->out.p);
        return NULL;
    }
    sb_puts(&c->out, "</xml>");
    return c->out.p;
}

/* cJSON reports a syntax error as a POINTER INTO THE TEXT IT WAS GIVEN and
 * nothing else, so the message was "JSON parse error near: " followed by the
 * rest of the file -- which in a 60-line input is most of the input, and which
 * says where the parser stopped only to a reader willing to count. The pointer
 * is enough to say it properly: the line and column are the newlines before it.
 * Tabs count as one column, so this is a byte column, which is what an editor
 * with tabs shows anyway. */
static void json_line_col(const char *text, const char *at, long *line, long *col){
    const char *p;
    *line = 1;
    *col = 1;
    if (at < text) return;
    for (p = text; *p != '\0' && p < at; ++p){
        if (*p == '\n'){ (*line)++; *col = 1; }
        else            (*col)++;
    }
}

/* read whole file into a malloc'd, NUL-terminated buffer (caller frees) */
static char *read_whole_file(const char *path){
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long n = ftell(f);
    fseek(f, 0, SEEK_SET);
    if (n < 0){ fclose(f); return NULL; }
    char *buf = (char*)malloc((size_t)n + 1);
    size_t rd = fread(buf, 1, (size_t)n, f);
    fclose(f);
    buf[rd] = 0;
    return buf;
}

int load_configuration_JSON(char *docname, experiment_total *exptotal){
    jconv conv;
    char *xmlstr;
    char *text = read_whole_file(docname);
    if (!text){ printf("JSON input: cannot read file %s\n", docname); return 0; }

    /* require_null_terminated = 1. cJSON_Parse stops at the end of the first
       value and never looks at what follows, so a file holding TWO documents --
       a merge conflict resolved by keeping both halves, a short copy with the
       tail of the longer one still behind it -- ran the first one and reported
       nothing at all about the second. With the flag set the parser fails at
       the first byte after the document, which is the position printed below. */
    const char *end = NULL;
    cJSON *root = cJSON_ParseWithOpts(text, &end, 1);
    if (!root){
        const char *e = cJSON_GetErrorPtr();
        if (e != NULL && e >= text){
            long line, col;
            char near[41];
            size_t k;
            json_line_col(text, e, &line, &col);
            /* one short excerpt, not the tail of the file, and with the
               newlines taken out so the position line stays one line */
            for (k = 0; k + 1 < sizeof near && e[k] != '\0'; ++k)
                near[k] = (e[k] == '\n' || e[k] == '\r' || e[k] == '\t') ? ' ' : e[k];
            near[k] = '\0';
            /* file:line:column FIRST, the way a compiler writes it, so an
               editor and everything else that reads this format can jump to
               the byte instead of the reader counting lines. */
            printf("%s:%ld:%ld: JSON parse error near \"%s\"\n",
                   docname, line, col, near);
        } else {
            printf("%s: JSON parse error: position unknown\n", docname);
        }
        free(text);
        return 0;
    }

    /* emit_children walks the root with cJSON_ArrayForEach and skips every
       child whose ->string is NULL -- which is every item of an ARRAY. So a
       JSON array, or a bare string or number, converted to <xml></xml>: an
       empty configuration that parsed cleanly, and the complaint that reached
       the user named the first field the validator missed instead of the shape
       of the document. */
    if (!cJSON_IsObject(root)){
        printf("JSON input: %s: root must be an object\n", docname);
        cJSON_Delete(root);
        free(text);
        return 0;
    }

    /* Comments first: nothing below may see them. Then the keys the grammar
       does not have, reported -- BEFORE the conversion, so the message names
       the key the author wrote and not the element this file would generate
       from it -- and removed with whatever they hold, because nothing below
       may judge what the XML route would never read. Then the two refusals of
       the document's SHAPE, and the element names, on what is left. */
    json_strip_comments(root);
    {
        const char *badname = json_drop_unknown(root, "");
        if (badname != NULL){
            printf("JSON input: %s: \"%s\" cannot be an XML element name\n",
                   docname, badname);
            cJSON_Delete(root);
            free(text);
            return 0;
        }
    }
    {
        char where[600];
        if (json_find_duplicate(root, "", where, sizeof where)){
            printf("JSON input: %s: duplicate key \"%s\": a key may appear only "
                   "once in an object\n", docname, where);
            cJSON_Delete(root);
            free(text);
            return 0;
        }
        if (json_find_bad_repeat(root, "", where, sizeof where)){
            printf("JSON input: %s: %s: an array of arrays or of objects repeats its "
                   "element, and only " JSON_REPEAT_PATH " may repeat\n", docname, where);
            cJSON_Delete(root);
            free(text);
            return 0;
        }
    }

    const char *bad = json_bad_key(root);
    if (bad){
        printf("JSON input: %s: \"%s\" cannot be an XML element name\n", docname, bad);
        cJSON_Delete(root);
        free(text);
        return 0;
    }

    xmlstr = json_to_xml(root, &conv);
    cJSON_Delete(root);
    free(text);
    if (xmlstr == NULL){
        printf("JSON input: %s: %s\n", docname, conv.err);
        return 0;
    }

    xmlDocPtr doc = xmlReadMemory(xmlstr, (int)strlen(xmlstr), docname, NULL, 0);
    free(xmlstr);
    if (doc == NULL){ printf("JSON input: generated XML failed to parse\n"); return 0; }

    /* json_drop_unknown has already reported every key that is not in the
       grammar. The shared loader makes the same check on the elements it is
       given, and those elements are the ones THIS FILE generated -- so left on
       it would name each mistake twice, the second time as <max_time> in
       <parallelization> for an author who wrote "max_time" in "parallelization"
       and has no document with angle brackets in it to look at. Restored
       afterwards: the flag belongs to the module, not to this call. */
    {
        int rc;
        input_set_unknown_warnings(0);
        rc = load_configuration_from_doc(doc, docname, exptotal);
        input_set_unknown_warnings(1);
        return rc;
    }
}
