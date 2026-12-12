#ifndef NIST_GOLDEN_READER_HPP
#define NIST_GOLDEN_READER_HPP

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace golden {

struct Row {
    int id, kind, idx, dim, m;
    std::vector<double> b;
    double ssr;
    std::vector<double> R;
};

inline std::vector<Row> load(const char* path) {
    std::vector<Row> rows;
    std::FILE* f = std::fopen(path, "r");
    if (!f) {
        std::printf("FATAL: no puedo abrir %s\n", path);
        std::exit(2);
    }
    std::string line;
    int ch;
    while (true) {
        line.clear();
        while ((ch = std::fgetc(f)) != EOF && ch != '\n') line.push_back((char)ch);
        if (line.empty() && ch == EOF) break;
        if (line.empty()) continue;

        std::vector<double> v;
        std::size_t pos = 0;
        while (pos <= line.size()) {
            std::size_t comma = line.find(',', pos);
            std::string tok = line.substr(pos, comma == std::string::npos
                                                   ? std::string::npos
                                                   : comma - pos);
            if (!tok.empty()) v.push_back(std::strtod(tok.c_str(), nullptr));
            if (comma == std::string::npos) break;
            pos = comma + 1;
        }
        Row r;
        r.id = (int)v[0]; r.kind = (int)v[1]; r.idx = (int)v[2];
        r.dim = (int)v[3]; r.m = (int)v[4];
        for (int j = 0; j < r.dim; ++j) r.b.push_back(v[5 + j]);
        r.ssr = v[5 + r.dim];
        for (int i = 0; i < r.m; ++i) r.R.push_back(v[6 + r.dim + i]);
        rows.push_back(std::move(r));
        if (ch == EOF) break;
    }
    std::fclose(f);
    return rows;
}

} // namespace golden

#endif
