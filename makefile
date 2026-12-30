#   make            build the programs
#   make test       compare them with the original version
#   make clean      remove what was built

CXX ?= g++
CXXFLAGS ?= -O3
FLAGS := -std=c++17 -Wall -Wextra -Ishared -pthread $(CXXFLAGS)

PROGRAMS := MotifZscore/MotifZScore MakeNetwork/MakeNetwork MotifChange/MotifChange

all: $(PROGRAMS)

MotifZscore/MotifZScore: MotifZscore/main.cpp
MakeNetwork/MakeNetwork: MakeNetwork/main.cpp
MotifChange/MotifChange: MotifChange/main.cpp
$(PROGRAMS): shared/text.cpp $(wildcard shared/*.hpp)
	$(CXX) $(FLAGS) $(filter %.cpp,$^) -o $@ $(LDFLAGS)

test: all
	tests/run.sh

clean:
	rm -f $(PROGRAMS)
	rm -rf build

.PHONY: all test clean
