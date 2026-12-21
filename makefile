PC := $(shell hostname -s)
-include makefile.$(PC)

OJ_BUNDLE ?= oj-bundle
BUNDLE_CXX ?= g++
TEST_CXXFLAGS ?= -std=c++20 -O2 -I .
LIBRARY := $(CURDIR)
PYTHON ?= python3

CASE ?=
FILE ?= sample
BUNDLED = $(FILE)_bundled
PRO ?= pro
DATA = $(CASE).in

ifeq ($(strip $(CASE)),)
CMD = ./$(PRO)
else
CMD = ./$(PRO) < ./$(DATA)
endif

OJ_VERIFY ?= oj-verify
VERIFY_CXX ?= g++
VERIFY_JOBS ?= 2

.PHONY: test
.PHONY: vscode configure
.PHONY: readme docs verify
.PHONY: add_lib
.PHONY: add_atcoder add_abc_a add_abc_b add_abc_c add_abc_d add_abc_e add_abc_f add_abc_g add_abc_h add_arc add_agc
.PHONY: add_aoj add_course add_icpc add_pck
.PHONY: add_yukicoder add_qoj add_codeforces add_library_checker add_mytest add_test
.PHONY: setup

test:
	@set -e; \
	flags="$$($(PYTHON) $(LIBRARY)/.verify-helper/tools/setup_includes.py --bundle-flags)"; \
	CXX="$(BUNDLE_CXX)" $(OJ_BUNDLE) $$flags "$(FILE).cpp" > $(BUNDLED).cpp.tmp; \
	$(PYTHON) $(LIBRARY)/.verify-helper/tools/rewrite_bundle_lines.py $(BUNDLED).cpp.tmp --library "$(LIBRARY)"; \
	mv $(BUNDLED).cpp.tmp $(BUNDLED).cpp; \
	"$(BUNDLE_CXX)" $(TEST_CXXFLAGS) $(BUNDLED).cpp -o "$(PRO)"; \
	echo "$(CMD)"; \
	$(CMD)

vscode:
	$(PYTHON) .verify-helper/tools/setup_includes.py --vscode --cxx "$(BUNDLE_CXX)"

configure: vscode
	$(PYTHON) .verify-helper/tools/setup_includes.py --cxx "$(VERIFY_CXX)"

math: configure
	$(PYTHON) .verify-helper/tools/convert_hatena_math.py

link: configure
	$(PYTHON) .verify-helper/tools/update_document_links.py

docs: math readme
	$(PYTHON) -c 'from pathlib import Path; src = Path("README.md").read_text(encoding="utf-8"); prefix = "→ [本アルゴリズム集をデプロイしたページ](https://drken1215.github.io/algorithm/)"; src = src.removeprefix(prefix).lstrip("\n"); Path(".verify-helper/docs/index.md").write_text(src, encoding="utf-8")'
	$(PYTHON) .verify-helper/tools/docs_with_includes.py --cxx "$(VERIFY_CXX)" -j $(VERIFY_JOBS)

verify: configure
	$(OJ_VERIFY) run -j $(VERIFY_JOBS) $(TEST)
	$(PYTHON) .verify-helper/tools/sync_local_verification.py export

setup:
	bash .verify-helper/tools/setup_environment.sh

add_lib:
	$(PYTHON) .verify-helper/tools/add_library.py --lib "$(TITLE)"

add_test:
	@if [ -z "$(TITLE)" ]; then \
		echo "Error: TITLE is required."; \
		echo "Usage: make add_atcoder TITLE=EDPC_Z_monge_shortest_path_by_cht"; \
		exit 1; \
	fi
	@if [ -z "$(TEST_DIR)" ] || [ -z "$(TEST_EXT)" ]; then \
		echo "Error: TEST_DIR and TEST_EXT are required."; \
		exit 1; \
	fi
	@mkdir -p "$(TEST_DIR)"
	@cpp="$(TEST_DIR)/$(TITLE)$(TEST_EXT)"; \
	md="$(TEST_DIR)/$(TITLE)$(patsubst %.cpp,%.md,$(TEST_EXT))"; \
	if [ -e "$$cpp" ] || [ -e "$$md" ]; then \
		echo "Error: File already exists."; \
		exit 1; \
	fi; \
	if [ "$(TEST_TYPE)" = "mytest" ]; then \
		printf '%s\n' \
			'#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"' \
			'' \
			'#include <bits/stdc++.h>' \
			'using namespace std;' \
			'' \
			'#include "template.hpp"' \
			'' \
			'void my_test() {' \
			'    ' \
			'}' \
			'' \
			'void librarychecker() {' \
			'    int A, B;' \
			'    cin >> A >> B;' \
			'    cout << A + B << endl;' \
			'}' \
			'' \
			'int main() {' \
			'    my_test();' \
			'    librarychecker();' \
			'}' \
			> "$$cpp"; \
	else \
		printf '%s\n' \
			'#define PROBLEM ""' \
			'' \
			'#include <bits/stdc++.h>' \
			'using namespace std;' \
			'' \
			'int main() {' \
			'    ' \
			'}' \
			> "$$cpp"; \
	fi; \
	printf '%s\n' \
		'---' \
		'title: ' \
		'documentation_of: ./$(TITLE)$(TEST_EXT)' \
		'description: ' \
		'index: ' \
		'---' \
		> "$$md"; \
	if [ "$(TEST_TYPE)" != "mytest" ]; then \
		printf '%s\n' \
			'' \
			'## 問題概要' \
			'' \
			'## 制約' \
			'' \
			'## 解法メモ' \
			'' \
			>> "$$md"; \
	fi; \
	echo "Created: $$cpp"; \
	echo "Created: $$md"

add_atcoder: TEST_DIR = tests/AtCoder
add_atcoder: TEST_EXT = .cpp
add_atcoder: add_test

add_abc_a: TEST_DIR = tests/AtCoder/ABC_A
add_abc_a: TEST_EXT = .cpp
add_abc_a: add_test

add_abc_b: TEST_DIR = tests/AtCoder/ABC_B
add_abc_b: TEST_EXT = .cpp
add_abc_b: add_test

add_abc_c: TEST_DIR = tests/AtCoder/ABC_C
add_abc_c: TEST_EXT = .cpp
add_abc_c: add_test

add_abc_d: TEST_DIR = tests/AtCoder/ABC_D
add_abc_d: TEST_EXT = .cpp
add_abc_d: add_test

add_abc_e: TEST_DIR = tests/AtCoder/ABC_E
add_abc_e: TEST_EXT = .cpp
add_abc_e: add_test

add_abc_f: TEST_DIR = tests/AtCoder/ABC_F
add_abc_f: TEST_EXT = .cpp
add_abc_f: add_test

add_abc_g: TEST_DIR = tests/AtCoder/ABC_G
add_abc_g: TEST_EXT = .cpp
add_abc_g: add_test

add_abc_h: TEST_DIR = tests/AtCoder/ABC_H_Ex
add_abc_h: TEST_EXT = .cpp
add_abc_h: add_test

add_arc: TEST_DIR = tests/AtCoder/ARC
add_arc: TEST_EXT = .cpp
add_arc: add_test

add_agc: TEST_DIR = tests/AtCoder/AGC
add_agc: TEST_EXT = .cpp
add_agc: add_test

add_aoj: TEST_DIR = tests/AOJ
add_aoj: TEST_EXT = .test.cpp
add_aoj: add_test

add_course: TEST_DIR = tests/AOJ/Course
add_course: TEST_EXT = .test.cpp
add_course: add_test

add_icpc: TEST_DIR = tests/AOJ/ICPC
add_icpc: TEST_EXT = .test.cpp
add_icpc: add_test

add_pck: TEST_DIR = tests/AOJ/PCK
add_pck: TEST_EXT = .test.cpp
add_pck: add_test

add_yukicoder: TEST_DIR = tests/yukicoder
add_yukicoder: TEST_EXT = .test.cpp
add_yukicoder: add_test

add_qoj: TEST_DIR = tests/QOJ
add_qoj: TEST_EXT = .cpp
add_qoj: add_test

add_codeforces: TEST_DIR = tests/Codeforces
add_codeforces: TEST_EXT = .cpp
add_codeforces: add_test

add_library_checker: TEST_DIR = tests/LibraryChecker
add_library_checker: TEST_EXT = .test.cpp
add_library_checker: add_test

add_mytest: TEST_DIR = tests/MyTests
add_mytest: TEST_EXT = .test.cpp
add_mytest: TEST_TYPE = mytest
add_mytest: add_test
