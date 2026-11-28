CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: slope

slope: src/slope.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: slope
	./slope

clean:
	rm -f slope
