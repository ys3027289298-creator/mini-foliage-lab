CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: sort

sort: src/sort.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: sort
	./sort

clean:
	rm -f sort
