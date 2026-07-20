	using VecCoord = typename CosseratMass<DataTypes>::VecCoord;
	using VecDeriv = typename CosseratMass<DataTypes>::VecDeriv;
	struct ExactGaussStep {
		Mat6d A = Mat6d::Identity();
		Mat6d B = Mat6d::Zero();
	};

	struct RodFirstTrace {
		std::vector<MatX6d> starts;
		std::vector<MatX6d> gaussZeta;
		std::vector<ExactGaussStep> gaussSteps;
	};

	using RodFirstTraceCache = std::vector<RodFirstTrace>;
	using RodDirectionalTraceCache = std::vector<std::vector<MatX6d>>;
	using RodVelocityCache = std::vector<Eigen::VectorXd>;

	struct StripAssemblyContext {
		const RodFirstTrace *firstCompactLeft = nullptr;
		const RodFirstTrace *firstCompactRight = nullptr;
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
		std::shared_ptr<const RodVelocityCache> rodVelocities;
		std::shared_ptr<const RodDirectionalTraceCache> zetaDotRodStarts;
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

		const auto axial = Cosserat::shell::makeRodAxialDiscretization(
			nRods, nSections, length, owner.d_rodLengths.getValue());
		rodXNodes = axial.nodes;
		rodBases = Cosserat::shell::makeRodReferenceBases(
			nRods, radius, width, basePositions, geometryMode, closed);
		buildGaussPoints();
		invalidateCaches();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double localS(const GaussPoint &gp, const unsigned int rod) const
	{
		return gp.alpha * sectionLength(rod, gp.section);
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

	const MatXd &assembleMassCached(const VecCoord &x)
	{
		if (!massCacheValid || !Cosserat::shell::sameVec6Coordinates(massCacheX, x)) {
			if (canUseFullMassBlocks(x))
				massCache = denseMassFromBlocks(assembleFullMassBlocksCached(x));
			else
				massCache = assembleMass(x);
			massCacheX = x;
			massCacheValid = true;
		}
		return massCache;
	}

	std::vector<StripAssemblyContext> buildStripContexts() const
	{
		std::vector<StripAssemblyContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripAssemblyContext context;
			context.firstCompactLeft = &firstRodTraceCache[left];
			context.firstCompactRight = &firstRodTraceCache[right];
			contexts.push_back(std::move(context));
		}
		return contexts;
	}

	template<typename SectionStrains>
	const std::vector<StripAssemblyContext> &
	stripContextsCached(const VecCoord &x,
						 const SectionStrains &q)
	{
		if (!firstStripCacheValid || !Cosserat::shell::sameVec6Coordinates(firstStripCacheX, x)) {
			firstRodTraceCache = buildRodFirstTraceCache(q);
			firstStripCache = buildStripContexts();
			firstStripCacheX = x;
			firstStripCacheValid = true;
		}
		return firstStripCache;
	}
