# Why this works: the intuition, no equations required

This is the "explain it to a person" version. For the exact numbers and the
formal statement, see `../WRITEUP.md`. Here we just want to feel *why* the
thing is true.

## The setup, in plain words

Picture six neurons. They're all mutually suspicious of each other —
everyone inhibits everyone else, nobody excites anybody. There's no
cooperation in this model at all, only degrees of hostility. The only thing
keeping any of them alive is a constant outside push (`theta`) trying to
turn everyone on.

The graph just tells you, for each pair, how *hostile* they are to each
other:

- **An edge between two neurons = mild hostility.** They can tolerate each
  other being active at the same time.
- **No edge = serious hostility.** One will try hard to shut the other
  down.

A "fixed point" is just: pick a subset of neurons to be ON, and check two
things line up — (1) the ones you picked can actually sustain positive
activity given how much they're inhibiting each other, and (2) the
hostility they're generating is strong enough to keep everyone you didn't
pick OFF. If both check out, that subset is a legitimate steady state of
the network. If it's also *robust* — small nudges die out instead of
blowing up — it's a **stable** steady state, the kind you'd actually expect
to see if you just let the network run.

## The naive expectation: tight cliques should win

The obvious candidate for a stable state is a small clique: a group where
*everyone* is mildly hostile to everyone else in the group (so they can all
coexist), and everyone *outside* the group gets hit with serious hostility
from at least one member (so they can't sneak in). That's clean, and it's
provably correct — as long as no outsider manages to dodge the serious
hostility from every single group member.

In our graph, neurons {1,2,3} are exactly this kind of tight clique — mild
hostility to each other, all three bidirectionally connected. The catch:
neuron 6 happens to get mild hostility (an edge) from *all three* of them.
Neuron 6 is the one outsider who dodges every bullet. By the naive
reasoning, that should wreck {1,2,3} as a clean winning coalition — some
outsider can always partially muscle in.

## The twist: everyone finds a way to coexist anyway

Here's where it gets interesting. Instead of {1,2,3} cleanly winning (with
6 as a nuisance that ruins it), it turns out the network has a *completely
different* stable state where **all six** neurons — including 6, and two
more neurons (4, 5) that weren't even part of the original clique — settle
into positive activity together, each at a different level
(roughly 10%, 16%, 16%, 22%, 3%, 32% of maximum, respectively).

Why is this possible at all? Because we dialed the hostility levels to be
very close to each other — "mild" and "serious" hostility are both set
close to −1 (just −1 plus or minus a tiny amount). When hostility is nearly
uniform regardless of the specific graph, the network behaves almost like
a totally symmetric "everyone hates everyone equally" system — and in
*that* idealized system, letting everybody be active together is always a
perfectly fine equilibrium. The actual graph only nudges this symmetric
picture slightly. The entire trick of this construction is choosing the
graph and the tiny hostility gap so that the nudge doesn't tip any of the
six neurons' balance over into instability. It's delicate — think of
balancing six marbles on a surface that's almost perfectly flat, where the
tiny tilt you've added happens not to roll any of them off.

## The actual finding: a hidden smaller coalition inside the big one

Now for the part this project adds. Once you know the full six-neuron
state is stable, you can ask: does any *smaller* group of these same six
neurons, left alone, also form a legitimate (if possibly shaky) steady
state of its own?

Yes. If you switch off neurons 1 and 4 entirely, and let only
{2, 3, 5, 6} run, they settle into their own balanced state — all four at
the same activity level — and the hostility they send to neurons 1 and 4
is *just* enough to keep both of them suppressed. On its own, this is a
genuine equilibrium (though a fragile one — nudge it and it falls apart,
unlike the six-neuron state).

So we have two different, both mathematically valid, descriptions of what
this network can settle into:

- **Four neurons on, two held off** — self-consistent, but fragile.
- **All six on together** — self-consistent *and* robust/stable.

And the second one *contains* the first, in the sense that {2,3,5,6} is a
subset of {1,...,6}. That's exactly what it means for the six-neuron
stable state to be "non-minimal": a smaller, self-sufficient coalition is
sitting inside the bigger stable one.

## Why this isn't a contradiction

It feels like it should be a contradiction — if four neurons can lock the
other two out, why would the other two ever get back in? The resolution:
"locking someone out" is not an absolute property of a group, it's
*relative to who else is in the room*. When only {2,3,5,6} are active, they
each run hot (because they only have to split the hostility traffic among
four neurons), and that heat is just enough to suppress 1 and 4. But once 1
and 4 force their way into the conversation, {2,3,5,6}'s own activity
levels drop and spread out (they're now also being inhibited by 1 and 4),
and in *that* renegotiated balance, 1 and 4 turn out to get just enough
breathing room to stay on after all.

Nothing in the model's equations says these two balances have to agree —
"can this group sustain itself alone" and "can this group plus more people
all sustain themselves together" are genuinely independent questions. This
graph happens to answer "yes" to both, for two different candidate groups
of the same six neurons. That's the whole phenomenon. It isn't deep; it's
just a fact about this particular, carefully engineered graph that nobody
had previously stopped to check.

## One honest caveat

The margin by which {2,3,5,6} manages to suppress 1 and 4 is tiny (about
0.3% of their own activity level) — this is not a robust, structural
reason, it's a near-exact balancing act specific to this graph and these
parameters. That's consistent with how this graph was built in the first
place: deliberately, at the edge of what the inequalities allow, not as an
example of some general rule.
