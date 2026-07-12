	using VecCoord = typename CosseratMass<DataTypes>::VecCoord;
	using VecDeriv = typename CosseratMass<DataTypes>::VecDeriv;
	using SecondTrace = Cosserat::shell::PcsSecondTrace;

	using FirstTrace = std::pair<std::vector<MatX6d>, std::vector<MatX6d>>;

	struct RodFirstTrace {
		std::vector<MatX6d> starts;
	};

	using RodFirstTraceCache = std::vector<RodFirstTrace>;
	using RodSecondTrace = SecondTrace;
	using RodSecondTraceCache = std::vector<RodSecondTrace>;

	struct StripAssemblyContext {
		std::vector<int> active;
		std::vector<int> activePos;
		Eigen::Index m = 0;
		FirstTrace firstLeft;
		FirstTrace firstRight;
			SecondTrace secondLeft;
			SecondTrace secondRight;
			const RodFirstTrace *firstCompactLeft = nullptr;
			const RodFirstTrace *firstCompactRight = nullptr;
			const RodSecondTrace *secondCompactLeft = nullptr;
			const RodSecondTrace *secondCompactRight = nullptr;
		};

	struct MassBlocks {
		std::vector<MatXd> self;
		std::vector<MatXd> cross;
	};

	struct CoupledMassBlocks {
		MassBlocks q;
		MatXd qBase;
		MatXd baseBase;
	};

	struct StripVelocityContext {
		Eigen::VectorXd qdotActive;
		Eigen::VectorXd qdotLeft;
		Eigen::VectorXd qdotRight;
		std::vector<MatX6d> zetaDotLeftStarts;
		std::vector<MatX6d> zetaDotRightStarts;
		std::vector<MatX6d> zetaDotLeftRodStarts;
		std::vector<MatX6d> zetaDotRightRodStarts;
	};

	unsigned int nRods = 0;
	unsigned int nSections = 0;
		bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	double density = 1.0;
	double thickness = 0.01;
	double drillingAlpha = 0.05;
	double massScale = 80.0;
	bool enableConvectiveInertia = true;
	bool enableConsistentGravity = false;
	bool exactRecursiveKinematics = false;
	bool includeZDot = true;
	bool includeAd = true;
	bool parallelAssembly = true;
	unsigned int parallelAssemblyThreads = 8;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool useBaseFrameStatesInAssembly = false;
	bool baseFrameStatesAreIndependent = false;
	bool assembleBaseFrameMass = false;
	std::vector<double> xNodes;
	std::vector<double> rodLengths;
	std::vector<std::vector<double>> rodXNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	bool massCacheValid = false;
	VecCoord massCacheX;
	MatXd massCache;
	bool massBlocksCacheValid = false;
	VecCoord massBlocksCacheX;
	MassBlocks massBlocksCache;
	bool coupledMassCacheValid = false;
	VecCoord coupledMassCacheX;
	std::vector<Transform> coupledMassCacheBases;
	CoupledMassBlocks coupledMassCache;
	bool firstStripCacheValid = false;
	VecCoord firstStripCacheX;
		std::vector<StripAssemblyContext> firstStripCache;
		RodFirstTraceCache firstRodTraceCache;
		bool secondStripCacheValid = false;
		VecCoord secondStripCacheX;
		std::vector<StripAssemblyContext> secondStripCache;
		RodSecondTraceCache secondRodTraceCache;

		std::size_t stateEntryCount() const { return static_cast<std::size_t>(nRods) * nSections; }
		std::size_t qSize() const { return stateEntryCount() * 6; }
		Eigen::Index rodDofCount() const { return static_cast<Eigen::Index>(nSections * 6); }
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	void configure(const CosseratMass<DataTypes> &owner)
	{
			nRods = std::max(1u, owner.d_nRods.getValue());
			nSections = std::max(1u, owner.d_nSections.getValue());
			length = static_cast<double>(owner.d_length.getValue());
		radius = static_cast<double>(owner.d_radius.getValue());
		width = static_cast<double>(owner.d_width.getValue());
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		density = static_cast<double>(owner.d_density.getValue());
		thickness = static_cast<double>(owner.d_shellThickness.getValue());
		drillingAlpha = static_cast<double>(owner.d_drillingAlpha.getValue());
		massScale = static_cast<double>(owner.d_massScale.getValue());
		enableConvectiveInertia = owner.d_enableConvectiveInertia.getValue();
		enableConsistentGravity = owner.d_enableConsistentGravity.getValue();
		exactRecursiveKinematics = owner.d_inertiaKinematics.getValue() == "exact_recursive";
		includeZDot = owner.d_includeZDot.getValue();
		includeAd = owner.d_includeAd.getValue();
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		useBaseFrameStatesInAssembly = owner.d_useBaseFrameStatesInAssembly.getValue();
		baseFrameStatesAreIndependent = owner.d_baseFrameStatesAreIndependent.getValue();
		assembleBaseFrameMass = owner.d_assembleBaseFrameMass.getValue();

		xNodes.resize(static_cast<std::size_t>(nSections) + 1);
		for (unsigned int i = 0; i <= nSections; ++i)
			xNodes[i] = length * static_cast<double>(i) / static_cast<double>(nSections);

		rodLengths.assign(nRods, length);
		const auto &rodLengthData = owner.d_rodLengths.getValue();
		if (rodLengthData.size() == nRods) {
			for (unsigned int rod = 0; rod < nRods; ++rod) {
				const double value = static_cast<double>(rodLengthData[rod]);
				rodLengths[rod] = value > 1.0e-12 ? value : length;
			}
		}
		rodXNodes.assign(nRods, std::vector<double>(static_cast<std::size_t>(nSections) + 1, 0.0));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int i = 0; i <= nSections; ++i)
				rodXNodes[rod][i] = rodLengths[rod] * static_cast<double>(i) / static_cast<double>(nSections);

		const auto generatedBases = Cosserat::shell::makeRodBasePositions(nRods, radius, width, basePositions, geometryMode);
		const auto generatedRotations = Cosserat::shell::makeRodBaseRotations(generatedBases, geometryMode, closed);
		rodBases.resize(nRods);
		for (unsigned int a = 0; a < nRods; ++a) {
			rodBases[a].R = generatedRotations[a];
			rodBases[a].r = generatedBases[a];
		}
		buildGaussPoints();
		invalidateCaches();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes.empty() ? xNodes : rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double localS(const GaussPoint &gp, const unsigned int rod) const
	{
		return gp.alpha * sectionLength(rod, gp.section);
	}

	std::pair<unsigned int, double> sectionAndSFromUnitX(const unsigned int rod, const double x) const
	{
		const double scaled = std::clamp(x, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int sec = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::min(1.0, std::max(0.0, scaled - static_cast<double>(sec)));
		return {sec, alpha * sectionLength(rod, sec)};
	}

	void invalidateCaches()
	{
		massCacheValid = false;
		massCacheX.clear();
		massCache.resize(0, 0);
		massBlocksCacheValid = false;
		massBlocksCacheX.clear();
		massBlocksCache = MassBlocks();
		coupledMassCacheValid = false;
		coupledMassCacheX.clear();
		coupledMassCacheBases.clear();
		coupledMassCache = CoupledMassBlocks();
		firstStripCacheValid = false;
		firstStripCacheX.clear();
		firstStripCache.clear();
		firstRodTraceCache.clear();
			secondStripCacheValid = false;
			secondStripCacheX.clear();
			secondStripCache.clear();
			secondRodTraceCache.clear();
		}

	bool sameCoords(const VecCoord &a, const VecCoord &b) const
	{
		if (a.size() != b.size())
			return false;
		for (std::size_t i = 0; i < a.size(); ++i)
			for (int c = 0; c < 6; ++c)
				if (a[i][c] != b[i][c])
					return false;
		return true;
	}

	bool sameBases(const std::vector<Transform> &a, const std::vector<Transform> &b) const
	{
		if (a.size() != b.size())
			return false;
		for (std::size_t i = 0; i < a.size(); ++i) {
			if (!a[i].R.isApprox(b[i].R, 0.0) || !a[i].r.isApprox(b[i].r, 0.0))
				return false;
		}
		return true;
	}

	std::size_t baseDofCount() const { return static_cast<std::size_t>(nRods) * 6; }

	std::vector<Transform> currentRodBases(const CosseratMass<DataTypes> &owner,
										   const bool useLinkedBaseStates) const
	{
		return Cosserat::shell::readLinkedRodBases(owner.l_baseFrameStates, rodBases, nRods, useLinkedBaseStates);
	}

	bool hasPerRodBaseState(const CosseratMass<DataTypes> &owner) const
	{
		return Cosserat::shell::hasIndependentRodBaseStates(owner.l_baseFrameStates, nRods);
	}

	bool shouldAssembleBaseMass(const CosseratMass<DataTypes> &owner) const
	{
		return assembleBaseFrameMass
			&& useBaseFrameStatesInAssembly
			&& baseFrameStatesAreIndependent
			&& hasPerRodBaseState(owner);
	}

	Eigen::VectorXd readBaseDeriv(const CosseratMass<DataTypes> &owner,
								  const sofa::core::MechanicalParams *mparams,
								  const bool dx) const
	{
		if (!mparams)
			return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		return Cosserat::shell::readLinkedBaseValues(
				owner.l_baseFrameStates, nRods,
				[mparams, dx](const auto *state) { return dx ? mparams->readDx(state) : mparams->readV(state); });
	}

	Eigen::VectorXd readBaseForce(const CosseratMass<DataTypes> &owner,
								  const sofa::core::MechanicalParams *mparams) const
	{
		if (!mparams)
			return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		return Cosserat::shell::readLinkedBaseValues(
				owner.l_baseFrameStates, nRods,
				[mparams](const auto *state) { return mparams->readF(state); });
	}

	void addBaseVectorToMultiVec(const CosseratMass<DataTypes> &owner,
								 sofa::core::MultiVecDerivId id,
								 const Eigen::VectorXd &values,
								 const double factor) const
	{
		Cosserat::shell::addLinkedBaseValues(owner.l_baseFrameStates, nRods, id, values, factor);
	}

	bool canUseFullMassBlocks(const VecCoord &x) const
	{
		return x.size() == stateEntryCount()
			&& nRods >= 2
			&& stripCount() > 0;
	}

	AdCache buildAdCache(const SectionStrains &q) const
	{
		return Cosserat::shell::buildAdCache(q);
	}

	const MatXd &assembleMassCached(const VecCoord &x)
	{
		if (!massCacheValid || !sameCoords(massCacheX, x)) {
			if (canUseFullMassBlocks(x))
				massCache = denseMassFromBlocks(assembleFullMassBlocksCached(x));
			else
				massCache = assembleMass(x);
			massCacheX = x;
			massCacheValid = true;
		}
		return massCache;
	}

	template<typename SectionStrains>
	std::vector<StripAssemblyContext>
	buildStripContexts(const SectionStrains &q, const bool needSecond) const
	{
		const AdCache adCache = buildAdCache(q);
		std::vector<StripAssemblyContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripAssemblyContext context;
				context.active = activeDofs(nSections, left, right);
				context.m = static_cast<Eigen::Index>(context.active.size());
				context.activePos = activePositions(qSize(), context.active);
				if (needSecond) {
					if (secondRodTraceCache.size() == nRods) {
						context.secondCompactLeft = &secondRodTraceCache[left];
						context.secondCompactRight = &secondRodTraceCache[right];
					} else {
						context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, context.activePos, context.m, adCache);
						context.secondRight = zetaTraceTaylor1SecondLocal(q, right, context.activePos, context.m, adCache);
					}
				} else {
					if (firstRodTraceCache.size() == nRods) {
						context.firstCompactLeft = &firstRodTraceCache[left];
						context.firstCompactRight = &firstRodTraceCache[right];
				}
				context.firstLeft = zetaTraceTaylor1Local(q, left, context.activePos, context.m, adCache);
				context.firstRight = zetaTraceTaylor1Local(q, right, context.activePos, context.m, adCache);
			}
			contexts.push_back(std::move(context));
		}
		return contexts;
	}

	template<typename SectionStrains>
	const std::vector<StripAssemblyContext> &
	stripContextsCached(const VecCoord &x,
						 const SectionStrains &q,
						 const bool needSecond)
	{
			if (needSecond) {
				if (!secondStripCacheValid || !sameCoords(secondStripCacheX, x)) {
					secondRodTraceCache = buildRodSecondTraceCache(q);
					secondStripCache = buildStripContexts(q, true);
					secondStripCacheX = x;
					secondStripCacheValid = true;
				}
			return secondStripCache;
		}

		if (!firstStripCacheValid || !sameCoords(firstStripCacheX, x)) {
			firstRodTraceCache = buildRodFirstTraceCache(q);
			firstStripCache = buildStripContexts(q, false);
			firstStripCacheX = x;
			firstStripCacheValid = true;
		}
		return firstStripCache;
	}
