---
layout: page
title: "Films — five-minute explainers"
permalink: /films/
---
Sixteen short animated explainers, one per core concept, each played in class before the hands-on block that uses it. Films marked *in production* show their key points and, where a good one exists, an external video to watch meanwhile.

{% for s in (1..4) %}
## Session {{ s }}
{% assign fs = site.data.films | where: "session", s %}
{% for f in fs %}{% include film.html id=f.id %}{% endfor %}
{% endfor %}
