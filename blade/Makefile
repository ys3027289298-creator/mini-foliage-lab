CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: blade

blade: src/blade.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: blade
	./blade

clean:
	rm -f blade
