CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: percept

percept: src/percept.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: percept
	./percept

clean:
	rm -f percept
