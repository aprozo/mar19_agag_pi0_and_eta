#ifndef __MIXER__
#define __MIXER__
// Event mixing: photons of the current event are paired with photons of the previous `depth` events of the same class.
#include <deque>
#include <map>
#include <vector>
template <class T> class Mixer {
public:
	Mixer(size_t depth_ = 30) : depth(depth_) {}
	// f(current photon, photon from an older event)
	template <class F> void mix(Long64_t key, const std::vector<T> & event, F f) {
		auto & pool = pools[key];
		for (const auto & old : pool) for (const auto & a : event) for (const auto & b : old) f(a, b);
		pool.push_back(event);
		if (pool.size() > depth) pool.pop_front();
	}
	// f(current photon, photon from an older event, weight): each event gets as many mixed pairs as same-event pairs, n(n-1)/2.
	// pend = kTRUE: an event that finds its pool empty is mixed with the next event of its class.
	template <class F> void mixNorm(Long64_t key, const std::vector<T> & event, F f, Bool_t pend = kFALSE) {
		auto & pool = pools[key];
		size_t np = 0;
		for (const auto & old : pool) np += old.size();
		if (pend) {
			auto it = pending.find(key);
			if (it != pending.end()) {
				for (const auto & p : it->second) { const Double_t wp = 0.5 * (p.size() - 1.) / event.size(); if (wp > 0) for (const auto & a : p) for (const auto & b : event) f(a, b, wp); }
				pending.erase(it);
			}
		}
		const Double_t w = np > 0 ? 0.5 * (event.size() - 1.) / np : 0.;
		if (w > 0) for (const auto & old : pool) for (const auto & a : event) for (const auto & b : old) f(a, b, w);
		else if (pend && np == 0 && event.size() > 1) pending[key].push_back(event);
		pool.push_back(event);
		if (pool.size() > depth) pool.pop_front();
	}
private:
	size_t depth;
	std::map<Long64_t, std::deque<std::vector<T>>> pools;
	std::map<Long64_t, std::vector<std::vector<T>>> pending;
};
#endif
