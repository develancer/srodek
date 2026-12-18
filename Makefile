CXXFLAGS = -Wall -Wextra -O2 -std=c++11
PACKAGES = shapelib proj geographiclib
CPPFLAGS += $(shell pkg-config --cflags $(PACKAGES) 2>/dev/null)
LDLIBS = $(shell pkg-config --libs $(PACKAGES) 2>/dev/null || echo -lshp -lproj -lGeographicLib)

ifeq ($(OPENMP),1)
CXXFLAGS += -fopenmp
endif

.PHONY: default test

default: srodek

srodek: srodek.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

test: srodek
	python3 test_srodek.py
