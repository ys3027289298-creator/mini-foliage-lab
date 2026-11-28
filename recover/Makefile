CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: recover

recover: src/recover.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: recover
	./recover

clean:
	rm -f recover
