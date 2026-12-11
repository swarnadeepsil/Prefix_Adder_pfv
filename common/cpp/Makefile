# CUDD_DIR = a *built* CUDD source tree (./configure && make).  Override:  make CUDD_DIR=/path/to/cudd
CUDD_DIR ?= $(HOME)/cudd
INC  = -I$(CUDD_DIR) -I$(CUDD_DIR)/cudd -I$(CUDD_DIR)/util -I$(CUDD_DIR)/mtr -I$(CUDD_DIR)/epd -I$(CUDD_DIR)/st
LIB ?= $(firstword $(wildcard $(CUDD_DIR)/cudd/.libs/libcudd.a $(CUDD_DIR)/lib/libcudd.a))
CXXFLAGS ?= -O2 -std=c++17 -Wall

pfv_bdd: pfv_bdd.cpp
	$(CXX) $(CXXFLAGS) $(INC) $< -o $@ $(LIB) -lm

clean:
	rm -f pfv_bdd
.PHONY: clean
