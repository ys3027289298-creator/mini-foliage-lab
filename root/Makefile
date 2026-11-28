CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: root

root: src/root.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: root
	./root

clean:
	rm -f root
