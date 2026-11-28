CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: daylight

daylight: src/daylight.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: daylight
	./daylight

clean:
	rm -f daylight
