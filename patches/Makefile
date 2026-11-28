CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: patches

patches: src/patches.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: patches
	./patches

clean:
	rm -f patches
