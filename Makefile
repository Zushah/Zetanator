CC ?= cc
SYSTEM := $(shell uname -s)
NATIVE :=
THREADS :=
ifneq ($(SYSTEM),Darwin)
NATIVE := -march=native
THREADS := -pthread
endif

CFLAGS ?= -O3 -flto -ffast-math $(NATIVE) $(THREADS) -std=c11 -Wall -Wextra -Wpedantic
LDFLAGS ?= -flto $(THREADS)
ifeq ($(SYSTEM),Linux)
LDFLAGS += -static
endif
LDLIBS ?= -lm

.PHONY: all clean
all: zetanate

zetanate: zetanator.c Makefile
	$(CC) $(CPPFLAGS) $(CFLAGS) $< $(LDFLAGS) $(LDLIBS) -o $@

clean:
	rm -f zetanate
