#ifndef LOADPATH_YAML_LITE_HPP
#define LOADPATH_YAML_LITE_HPP

// yaml_lite.hpp — a small, dependency-free YAML-SUBSET parser (std lib only).
//
// @design 2026-07-20 — this is deliberately NOT a full YAML implementation. It
// parses exactly the subset the loadpath model/alloy schema uses and errors
// clearly on the rest, in the spirit of an "era-appropriate" hand-written
// reader (no libyaml, no yaml-cpp). Supported:
//   * block mappings          key: value
//   * block sequences         - item      (and the "- key: value" inline-map form)
//   * nesting by indentation  (spaces only; a tab in indentation is an error)
//   * inline flow maps        {x: 1, y: 2}
//   * inline flow sequences   [a, b, c]
//   * scalars                 int / float(sci) / bool / null / string (quoted or not)
//   * comments                # to end of line (outside quotes)
// NOT supported (and rejected or ignored, never silently mis-parsed): multi-doc
// `---`, anchors/aliases, block scalars `|`/`>`, complex keys. Multi-doc is not
// required by our schema.
//
// The result is a loadpath::yaml::Node tree; model_io.hpp maps it onto the
// solver's Model structs.

#include <cctype>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace loadpath {
namespace yaml {

// ---------------------------------------------------------------------------
// Node — a parsed YAML value. Ordered map (insertion order preserved) so a
// round-trip through a generator stays stable.
// ---------------------------------------------------------------------------
class Node {
 public:
  enum class Type { Null, Bool, Int, Double, String, Seq, Map };

  Node() : type_(Type::Null) {}
  static Node makeNull() { return Node(); }
  static Node makeBool(bool b) { Node n; n.type_ = Type::Bool; n.b_ = b; return n; }
  static Node makeInt(long long i) { Node n; n.type_ = Type::Int; n.i_ = i; return n; }
  static Node makeDouble(double d) { Node n; n.type_ = Type::Double; n.d_ = d; return n; }
  static Node makeString(std::string s) {
    Node n; n.type_ = Type::String; n.s_ = std::move(s); return n;
  }
  static Node makeSeq() { Node n; n.type_ = Type::Seq; return n; }
  static Node makeMap() { Node n; n.type_ = Type::Map; return n; }

  Type type() const { return type_; }
  bool isNull() const { return type_ == Type::Null; }
  bool isBool() const { return type_ == Type::Bool; }
  bool isInt() const { return type_ == Type::Int; }
  bool isDouble() const { return type_ == Type::Double; }
  bool isNumber() const { return type_ == Type::Int || type_ == Type::Double; }
  bool isString() const { return type_ == Type::String; }
  bool isScalar() const {
    return type_ == Type::Null || type_ == Type::Bool || type_ == Type::Int ||
           type_ == Type::Double || type_ == Type::String;
  }
  bool isSeq() const { return type_ == Type::Seq; }
  bool isMap() const { return type_ == Type::Map; }

  // ---- scalar accessors -----------------------------------------------------
  bool asBool() const {
    if (type_ == Type::Bool) return b_;
    throw std::runtime_error("yaml: node is not a bool");
  }
  long long asInt() const {
    if (type_ == Type::Int) return i_;
    if (type_ == Type::Double) return static_cast<long long>(d_);
    throw std::runtime_error("yaml: node is not an int");
  }
  double asDouble() const {
    if (type_ == Type::Double) return d_;
    if (type_ == Type::Int) return static_cast<double>(i_);
    throw std::runtime_error("yaml: node is not a number");
  }
  const std::string& asString() const {
    if (type_ == Type::String) return s_;
    throw std::runtime_error("yaml: node is not a string");
  }

  // ---- sequence accessors ---------------------------------------------------
  const std::vector<Node>& seq() const {
    if (type_ != Type::Seq) throw std::runtime_error("yaml: node is not a sequence");
    return seq_;
  }
  std::vector<Node>& seq() {
    if (type_ != Type::Seq) throw std::runtime_error("yaml: node is not a sequence");
    return seq_;
  }
  void push(Node n) {
    if (type_ != Type::Seq) throw std::runtime_error("yaml: push on non-sequence");
    seq_.push_back(std::move(n));
  }

  // ---- map accessors --------------------------------------------------------
  bool has(const std::string& key) const {
    for (const auto& kv : map_)
      if (kv.first == key) return true;
    return false;
  }
  const Node& at(const std::string& key) const {
    for (const auto& kv : map_)
      if (kv.first == key) return kv.second;
    throw std::runtime_error("yaml: missing key '" + key + "'");
  }
  void set(const std::string& key, Node n) {
    for (auto& kv : map_)
      if (kv.first == key) { kv.second = std::move(n); return; }
    map_.emplace_back(key, std::move(n));
  }
  const std::vector<std::pair<std::string, Node>>& map() const {
    if (type_ != Type::Map) throw std::runtime_error("yaml: node is not a map");
    return map_;
  }

  // ---- convenience: numeric field with a default ---------------------------
  double num(const std::string& key, double dflt) const {
    if (isMap() && has(key) && at(key).isNumber()) return at(key).asDouble();
    return dflt;
  }

 private:
  Type type_;
  bool b_ = false;
  long long i_ = 0;
  double d_ = 0.0;
  std::string s_;
  std::vector<Node> seq_;
  std::vector<std::pair<std::string, Node>> map_;
};

// ===========================================================================
// Parser
// ===========================================================================
namespace detail {

inline std::string trim(const std::string& s) {
  std::size_t a = 0, b = s.size();
  while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

// Strip a trailing `#...` comment, honouring quotes. A '#' only starts a comment
// when at line start or preceded by whitespace (YAML rule), and not inside a
// quoted scalar.
inline std::string strip_comment(const std::string& line) {
  bool inSingle = false, inDouble = false;
  for (std::size_t i = 0; i < line.size(); ++i) {
    char c = line[i];
    if (c == '\'' && !inDouble) inSingle = !inSingle;
    else if (c == '"' && !inSingle) inDouble = !inDouble;
    else if (c == '#' && !inSingle && !inDouble) {
      if (i == 0 || std::isspace(static_cast<unsigned char>(line[i - 1])))
        return line.substr(0, i);
    }
  }
  return line;
}

struct Line {
  int indent;
  std::string content;
  int lineNo;
};

// A scalar token -> typed Node (int / double / bool / null / string).
inline Node scalar(const std::string& raw) {
  std::string s = trim(raw);
  if (s.empty()) return Node::makeNull();
  // quoted string
  if ((s.front() == '"' && s.back() == '"' && s.size() >= 2) ||
      (s.front() == '\'' && s.back() == '\'' && s.size() >= 2)) {
    return Node::makeString(s.substr(1, s.size() - 2));
  }
  if (s == "null" || s == "~" || s == "Null" || s == "NULL") return Node::makeNull();
  if (s == "true" || s == "True" || s == "TRUE") return Node::makeBool(true);
  if (s == "false" || s == "False" || s == "FALSE") return Node::makeBool(false);

  // numeric?  try integer first (no '.', 'e', 'E'), then double.
  auto looksNumeric = [](const std::string& t) {
    if (t.empty()) return false;
    std::size_t i = (t[0] == '+' || t[0] == '-') ? 1 : 0;
    if (i >= t.size()) return false;
    bool anyDigit = false;
    for (; i < t.size(); ++i) {
      char c = t[i];
      if (std::isdigit(static_cast<unsigned char>(c))) { anyDigit = true; continue; }
      if (c == '.' || c == 'e' || c == 'E' || c == '+' || c == '-') continue;
      return false;
    }
    return anyDigit;
  };
  if (looksNumeric(s)) {
    const bool isFloat = s.find_first_of(".eE") != std::string::npos;
    const char* begin = s.c_str();
    char* end = nullptr;
    if (!isFloat) {
      long long v = std::strtoll(begin, &end, 10);
      if (end && *end == '\0') return Node::makeInt(v);
    }
    double dv = std::strtod(begin, &end);
    if (end && *end == '\0') return Node::makeDouble(dv);
  }
  return Node::makeString(s);
}

// Find the top-level key/value colon in a block-map line: first ':' at flow
// depth 0, outside quotes, that is followed by whitespace or end-of-string.
// Returns std::string::npos if there is none.
inline std::size_t key_colon(const std::string& s) {
  bool inSingle = false, inDouble = false;
  int depth = 0;
  for (std::size_t i = 0; i < s.size(); ++i) {
    char c = s[i];
    if (c == '\'' && !inDouble) inSingle = !inSingle;
    else if (c == '"' && !inSingle) inDouble = !inDouble;
    else if (inSingle || inDouble) continue;
    else if (c == '{' || c == '[') ++depth;
    else if (c == '}' || c == ']') --depth;
    else if (c == ':' && depth == 0) {
      if (i + 1 == s.size() || std::isspace(static_cast<unsigned char>(s[i + 1])))
        return i;
    }
  }
  return std::string::npos;
}

// ---- flow parsing (single string, index-based) ---------------------------
inline Node parse_flow_value(const std::string& s, std::size_t& pos);

inline void skip_ws(const std::string& s, std::size_t& pos) {
  while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
}

// Read a flow scalar up to the next top-level ',', ':', '}' or ']'.
inline std::string read_flow_scalar(const std::string& s, std::size_t& pos) {
  skip_ws(s, pos);
  std::size_t start = pos;
  bool inSingle = false, inDouble = false;
  while (pos < s.size()) {
    char c = s[pos];
    if (c == '\'' && !inDouble) inSingle = !inSingle;
    else if (c == '"' && !inSingle) inDouble = !inDouble;
    else if (!inSingle && !inDouble &&
             (c == ',' || c == ':' || c == '}' || c == ']'))
      break;
    ++pos;
  }
  return s.substr(start, pos - start);
}

inline Node parse_flow_map(const std::string& s, std::size_t& pos) {
  Node n = Node::makeMap();
  ++pos;  // consume '{'
  skip_ws(s, pos);
  if (pos < s.size() && s[pos] == '}') { ++pos; return n; }
  while (pos < s.size()) {
    std::string key = trim(read_flow_scalar(s, pos));
    // unquote a quoted key
    if (key.size() >= 2 && ((key.front() == '"' && key.back() == '"') ||
                            (key.front() == '\'' && key.back() == '\'')))
      key = key.substr(1, key.size() - 2);
    skip_ws(s, pos);
    Node val;
    if (pos < s.size() && s[pos] == ':') {
      ++pos;
      val = parse_flow_value(s, pos);
    } else {
      val = Node::makeNull();  // lenient: `{id}` -> id: null
    }
    n.set(key, std::move(val));
    skip_ws(s, pos);
    if (pos < s.size() && s[pos] == ',') { ++pos; skip_ws(s, pos); continue; }
    if (pos < s.size() && s[pos] == '}') { ++pos; break; }
    throw std::runtime_error("yaml: malformed flow map near '" +
                             s.substr(pos) + "'");
  }
  return n;
}

inline Node parse_flow_seq(const std::string& s, std::size_t& pos) {
  Node n = Node::makeSeq();
  ++pos;  // consume '['
  skip_ws(s, pos);
  if (pos < s.size() && s[pos] == ']') { ++pos; return n; }
  while (pos < s.size()) {
    n.push(parse_flow_value(s, pos));
    skip_ws(s, pos);
    if (pos < s.size() && s[pos] == ',') { ++pos; skip_ws(s, pos); continue; }
    if (pos < s.size() && s[pos] == ']') { ++pos; break; }
    throw std::runtime_error("yaml: malformed flow sequence near '" +
                             s.substr(pos) + "'");
  }
  return n;
}

inline Node parse_flow_value(const std::string& s, std::size_t& pos) {
  skip_ws(s, pos);
  if (pos >= s.size()) return Node::makeNull();
  if (s[pos] == '{') return parse_flow_map(s, pos);
  if (s[pos] == '[') return parse_flow_seq(s, pos);
  return scalar(read_flow_scalar(s, pos));
}

// Parse a value token that appears after "key:" or "- " on a single line —
// dispatches to flow parsing or scalar.
inline Node value_token(const std::string& raw) {
  std::string s = trim(raw);
  if (s.empty()) return Node::makeNull();
  if (s.front() == '{' || s.front() == '[') {
    std::size_t pos = 0;
    Node n = parse_flow_value(s, pos);
    skip_ws(s, pos);
    if (pos != s.size())
      throw std::runtime_error("yaml: trailing text after flow value: '" + s + "'");
    return n;
  }
  return scalar(s);
}

// ---- block parsing (indentation-driven) ----------------------------------
class BlockParser {
 public:
  explicit BlockParser(std::vector<Line> lines) : lines_(std::move(lines)) {}

  Node parse() {
    if (idx_ >= lines_.size()) return Node::makeNull();
    return parseBlock(lines_[idx_].indent);
  }

 private:
  Node parseBlock(int indent) {
    if (idx_ < lines_.size() && startsWithDash(lines_[idx_].content))
      return parseSeq(indent);
    return parseMap(indent);
  }

  static bool startsWithDash(const std::string& c) {
    return c == "-" || (c.size() >= 2 && c[0] == '-' && c[1] == ' ');
  }

  Node parseSeq(int seqIndent) {
    Node n = Node::makeSeq();
    while (idx_ < lines_.size() && lines_[idx_].indent == seqIndent &&
           startsWithDash(lines_[idx_].content)) {
      std::string rest = trim(lines_[idx_].content.substr(1));
      if (rest.empty()) {
        // nested block on the following, more-indented lines
        ++idx_;
        if (idx_ < lines_.size() && lines_[idx_].indent > seqIndent)
          n.push(parseBlock(lines_[idx_].indent));
        else
          n.push(Node::makeNull());
      } else if (rest.front() == '{' || rest.front() == '[') {
        n.push(value_token(rest));
        ++idx_;
      } else if (key_colon(rest) != std::string::npos) {
        // "- key: value" — a block map whose first pair rides the dash line.
        // Rewrite this line as a map line at indent seqIndent+2 and let
        // parseMap consume it plus following aligned lines.
        lines_[idx_].indent = seqIndent + 2;
        lines_[idx_].content = rest;
        n.push(parseMap(seqIndent + 2));
      } else {
        n.push(scalar(rest));
        ++idx_;
      }
    }
    return n;
  }

  Node parseMap(int mapIndent) {
    Node n = Node::makeMap();
    while (idx_ < lines_.size() && lines_[idx_].indent == mapIndent &&
           !startsWithDash(lines_[idx_].content)) {
      const std::string& line = lines_[idx_].content;
      std::size_t colon = key_colon(line);
      if (colon == std::string::npos)
        throw std::runtime_error("yaml: expected 'key: value' at line " +
                                 std::to_string(lines_[idx_].lineNo) + ": '" +
                                 line + "'");
      std::string key = trim(line.substr(0, colon));
      if (key.size() >= 2 && ((key.front() == '"' && key.back() == '"') ||
                              (key.front() == '\'' && key.back() == '\'')))
        key = key.substr(1, key.size() - 2);
      std::string val = trim(line.substr(colon + 1));
      ++idx_;
      if (val.empty()) {
        if (idx_ < lines_.size() && lines_[idx_].indent > mapIndent)
          n.set(key, parseBlock(lines_[idx_].indent));
        else
          n.set(key, Node::makeNull());
      } else {
        n.set(key, value_token(val));
      }
    }
    return n;
  }

  std::vector<Line> lines_;
  std::size_t idx_ = 0;
};

}  // namespace detail

// Parse a YAML-subset document into a Node tree.
inline Node parse(const std::string& text) {
  using detail::Line;
  std::vector<Line> lines;
  std::size_t i = 0;
  int lineNo = 0;
  while (i <= text.size()) {
    std::size_t nl = text.find('\n', i);
    std::string raw = (nl == std::string::npos) ? text.substr(i)
                                                : text.substr(i, nl - i);
    ++lineNo;
    // strip a trailing '\r' (CRLF)
    if (!raw.empty() && raw.back() == '\r') raw.pop_back();
    std::string noComment = detail::strip_comment(raw);
    // measure indentation (spaces only; tab in indent is an error)
    int indent = 0;
    std::size_t p = 0;
    for (; p < noComment.size(); ++p) {
      if (noComment[p] == ' ') ++indent;
      else if (noComment[p] == '\t')
        throw std::runtime_error("yaml: tab in indentation at line " +
                                 std::to_string(lineNo));
      else
        break;
    }
    std::string content = detail::trim(noComment.substr(p));
    if (!content.empty()) lines.push_back(Line{indent, content, lineNo});
    if (nl == std::string::npos) break;
    i = nl + 1;
  }
  detail::BlockParser bp(std::move(lines));
  return bp.parse();
}

}  // namespace yaml
}  // namespace loadpath

#endif  // LOADPATH_YAML_LITE_HPP
