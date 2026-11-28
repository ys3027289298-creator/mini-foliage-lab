CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: sound

sound: src/sound.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: sound
	./sound

clean:
	rm -f sound
