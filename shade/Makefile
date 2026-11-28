CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: shade

shade: src/shade.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: shade
	./shade

clean:
	rm -f shade
